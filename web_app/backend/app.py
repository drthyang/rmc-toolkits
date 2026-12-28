# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

from __future__ import annotations

from collections import OrderedDict
from fnmatch import fnmatchcase
from pathlib import Path
import io
import ipaddress
import json
import math
import os
import platform
import re
import shutil
import stat
import subprocess
import sys
import threading
import unicodedata

import numpy as np
from flask import Flask, jsonify, request, send_file, send_from_directory
from flask.json.provider import DefaultJSONProvider
from flask_cors import CORS

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))
FRONTEND_DIST = PROJECT_ROOT / "web_app" / "frontend" / "dist"

from rmc_toolkits.ft_uncertainty import (
    FT_FILE_RE,
    file_sigma_column,
    ft_failure,
    ft_uncertainty_for_run,
    run_datasets,
    xray_dataset,
)
from rmc_toolkits.kde import UnitCellPositions, load_unit_cell_positions, oriented_kde_slice
from rmc_toolkits.orientation import site_orientation_histogram
from rmc_toolkits.pca_kde import (
    SiteDisplacements,
    load_site_displacements,
    site_ellipsoids,
    site_pca_kde,
)
from rmc_toolkits.triplets import APP_MAX_ANGLES, bond_angle_summary_from_file
from rmc_toolkits.clusters import cluster_distortion
from rmc_toolkits.distortion import APP_MAX_BONDS, polyhedral_distortion_from_file
from rmc_toolkits.ripples import dataset_file, ripples_for_run
from rmc_toolkits.site_labels import label_warnings
from rmc_toolkits.structure_basis import MAX_BASIS_SITES, basis_site_count, structure_basis
from rmc_toolkits.modulations import displacement_modulations
from rmc_toolkits.parsers import (
    Rmc6fParseReport,
    find_run_configuration,
    parse_rmc6f_atoms,
    read_cell_vectors,
    read_moves_metadata,
    read_chi_log,
    rmc6f_problem,
    read_dat_header,
    read_exafs_csv,
    read_rmc_csv,
    read_stog,
    read_stog_inp,
    read_stog_xy,
    related_r_value_logs,
    rwp_columns,
    write_frac_from_rmc6f,
)
from rmc_toolkits.plots import (
    CHI_HISTORY_Y_LABEL,
    bragg_is_tof,
    chi_history_labels,
    chi_history_ln,
    chi_terms_payload,
    close_plot,
    detect_plot_kind,
    make_plot,
    plot_to_png,
    series_titles,
    stog_function_label,
)
from rmc_toolkits.scaling import (
    ScalingConfig,
    autoscale,
    diagnostics_summary,
    scale_pipeline,
)
from rmc_toolkits.scaling_cli import (  # shared writer keeps CLI/API outputs identical
    CliError,
    _json_safe,
    _write_outputs,
    _resolve_targets as _resolve_scaling_targets,
    refuse_failed_fit,
    resolve_coefficients,
    stog_inp_closest_approach,
    usable_sigma,
)
from rmc_toolkits.scaling import auto_enforcement_cutoff, detect_first_peak_onset, validate_enforcement
from rmc_toolkits.scattering import number_density_from_mass_density
from rmc_toolkits.transforms import first_peak_zero, g_to_gk, gk_to_dr


def _finite_json(value):
    """``value`` with every non-finite float (NaN, +/-Inf) replaced by ``None``.

    Walks dicts, lists/tuples, NumPy arrays and NumPy scalars, so a masked region
    (NaN in an RMCProfile CSV or log) reaches the browser as JSON ``null`` — a gap
    the chart skips — instead of the bare token ``NaN`` that ``JSON.parse`` rejects.
    """
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {key: _finite_json(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_finite_json(item) for item in value]
    if isinstance(value, np.ndarray):
        return _finite_json(value.tolist())
    if isinstance(value, np.generic):
        return _finite_json(value.item())
    return value


class StrictJSONProvider(DefaultJSONProvider):
    """App-wide JSON provider that only ever emits strict (RFC 8259) JSON.

    Non-finite floats become ``null``; ``allow_nan=False`` is the guard that makes
    any path that slips past the sanitizer fail loudly instead of emitting ``NaN``.
    The common all-finite payload is serialized in one pass; only a payload that
    trips the guard is walked by :func:`_finite_json` and serialized again.
    """

    @staticmethod
    def default(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, np.generic):
            return o.item()
        return DefaultJSONProvider.default(o)

    def dumps(self, obj, **kwargs):
        kwargs.setdefault("default", self.default)
        kwargs.setdefault("ensure_ascii", self.ensure_ascii)
        kwargs.setdefault("sort_keys", self.sort_keys)
        kwargs["allow_nan"] = False
        try:
            return json.dumps(obj, **kwargs)
        except ValueError:
            return json.dumps(_finite_json(obj), **kwargs)


app = Flask(__name__, static_folder=str(FRONTEND_DIST), static_url_path="")
app.json = StrictJSONProvider(app)


# --- Who may call the server --------------------------------------------------
# The API has no login, so any page open in the user's browser could call it.
# Origin names the page that sent a scripted cross-site request. It is not enough
# alone: a foreign name pointed at this machine makes that page same-origin, and
# only the Host header shows it; and an image, script or frame of another site
# carries no Origin, only the browser's Sec-Fetch-Site label. All are checked on
# every request, before any route.

_HOST_RE = re.compile(r"([a-z0-9_-]+(?:\.[a-z0-9_-]+)*|\[[0-9a-f:.]+\])(?::([0-9]{1,5}))?")
_DEFAULT_PORTS = {"http": 80, "https": 443}
_LOCAL_ORIGIN_RE = re.compile(
    r"https?://(?:localhost|127(?:\.[0-9]{1,3}){3}|\[::1\])(?::[0-9]{1,5})?\Z", re.IGNORECASE
)
# The IPv6 addresses the server answers to: this machine, public, private, link-local.
# The rest, and the two ranges after them, are other ways to write an IPv4 address.
_IPV6_SERVED = [ipaddress.ip_network(net) for net in ("::1/128", "2000::/3", "fc00::/7", "fe80::/10")]
_IPV6_REFUSED = [ipaddress.ip_network(net) for net in ("2002::/16", "2001::/32")]
_IPV4_REFUSED = ipaddress.ip_network("0.0.0.0/8")


def _address_served(address) -> bool:
    """Whether a page may be opened at this IP address.

    ``0.0.0.0``, ``[::]`` and ``[::ffff:127.0.0.1]`` also reach a server that listens
    on this machine only, but a browser does not take them for this machine and
    leaves out Sec-Fetch-Site, so an image on a foreign page could not be told apart.
    """
    if address.version == 4:
        return address not in _IPV4_REFUSED
    return any(address in net for net in _IPV6_SERVED) and not any(address in net for net in _IPV6_REFUSED)


def _port_number(text: str) -> int | None:
    """A port, 1-65535, written in plain digits; None for anything else."""
    port = int(text) if re.fullmatch(r"[0-9]{1,5}", text) else 0
    return port if 1 <= port <= 65535 else None


def _split_host(text: str) -> tuple[str, int | None] | None:
    """``host[:port]`` as a browser spells it, or None when it is malformed or an
    address the server does not answer to. The one parser for the Host header,
    origins and the settings."""
    match = _HOST_RE.fullmatch(text.lower())
    if match is None:
        return None
    name, port = match[1], None
    if match[2] is not None:
        port = _port_number(match[2])
        if port is None:
            return None
    try:
        if name.startswith("["):
            address = ipaddress.IPv6Address(name[1:-1])
            name = f"[{address}]"
        elif re.fullmatch(r"[0-9]+|0x[0-9a-f]*", name.rpartition(".")[2]):
            address = ipaddress.IPv4Address(name)  # a browser reads such a name as an address
        else:
            return name, port
    except ValueError:
        return None
    return (name, port) if _address_served(address) else None


def _split_origin(text: str) -> tuple[str, str, int] | None:
    """``(scheme, host, port)`` of an http(s) origin, the default port filled in, or None."""
    scheme, _, rest = text.lower().partition("://")
    parts = _split_host(rest) if scheme in _DEFAULT_PORTS else None
    return None if parts is None else (scheme, parts[0], parts[1] or _DEFAULT_PORTS[scheme])


def _bind_host(environ) -> str:
    """``RMC_TOOLKITS_HOST``: one host name or IP address, or "" when unset."""
    host = (environ.get("RMC_TOOLKITS_HOST") or "").strip()
    try:
        address = ipaddress.ip_address(host)
        valid = address.is_unspecified or _address_served(address)  # may listen on 0.0.0.0 or ::
    except ValueError:
        valid = not host or (":" not in host and _split_host(host) is not None)
    if not valid:
        raise ValueError(
            f"RMC_TOOLKITS_HOST must be one host name or IP address, without scheme or port, got {host!r}"
        )
    return host


def access_settings(environ=None) -> tuple[frozenset[str], list[str]]:
    """``(host names, origins)`` configured in the environment, in a browser's spelling.

    - ``RMC_TOOLKITS_ALLOWED_HOSTS``: comma-separated names the server is opened
      by, beside ``localhost`` and IP addresses. A name in ``RMC_TOOLKITS_HOST``
      (the development server's bind address) counts as listed.
    - ``RMC_TOOLKITS_ALLOWED_ORIGINS``: comma-separated origins
      (``https://pages.example.org``) of pages served elsewhere that may call
      the API, beside this server's own page and pages on this machine.

    A malformed value is a ValueError naming the variable, never a guess.
    """
    environ = os.environ if environ is None else environ

    def entries(name: str) -> list[str]:
        return [item.strip().lower() for item in (environ.get(name) or "").split(",") if item.strip()]

    hosts = entries("RMC_TOOLKITS_ALLOWED_HOSTS")
    for host in hosts:
        parts = _split_host(host)
        if parts is None or parts[1] is not None:
            raise ValueError(
                "RMC_TOOLKITS_ALLOWED_HOSTS must list full host names (runs.example.org), separated by "
                f"commas, without scheme, port or wildcard (no leading dot or *), got {host!r}"
            )
    origins = []
    for origin in entries("RMC_TOOLKITS_ALLOWED_ORIGINS"):
        page = _split_origin(origin[:-1] if origin.endswith("/") else origin)
        if page is None:
            raise ValueError(
                "RMC_TOOLKITS_ALLOWED_ORIGINS must list full origins (https://pages.example.org), separated "
                f"by commas, with a valid host and port and without path or wildcard, got {origin!r}"
            )
        scheme, name, port = page
        # A browser leaves the scheme's default port out of the Origin header.
        origins.append(f"{scheme}://{name}" + ("" if port == _DEFAULT_PORTS[scheme] else f":{port}"))
    return frozenset((*hosts, _bind_host(environ).lower())), origins


def _stop_on_bad_setting(exc: ValueError):
    print(f"rmc-toolkits backend: error: {exc}", file=sys.stderr)
    raise SystemExit(2)


try:
    ALLOWED_HOSTS, CONFIGURED_ORIGINS = access_settings()
except ValueError as _exc:
    if __name__ != "__main__":  # under Gunicorn the exception stops the server
        raise
    _stop_on_bad_setting(_exc)

ALLOWED_ORIGINS = [
    _LOCAL_ORIGIN_RE,
    *(re.compile(re.escape(origin) + r"\Z", re.IGNORECASE) for origin in CONFIGURED_ORIGINS),
]
CORS(app, origins=ALLOWED_ORIGINS)
FRAME_POLICY = " ".join(("frame-ancestors 'self'", *CONFIGURED_ORIGINS))


def _host_allowed(host: str) -> bool:
    """``localhost``, an IP address or a configured name (a foreign name pointed at
    this machine keeps its name in Host, so an address there is never one)."""
    parts = _split_host(host)
    if parts is None:
        return False
    name = parts[0]
    # _split_host lets a name end in digits only when it is an IPv4 address.
    is_address = name.startswith("[") or name.rpartition(".")[2].isdigit()
    return is_address or name == "localhost" or name in ALLOWED_HOSTS


def _origin_allowed(origin: str, host: str) -> bool:
    """A page of this server (same name and port as Host; the scheme may differ
    behind a TLS proxy), or one that :func:`access_settings` allows."""
    page, server = _split_origin(origin), _split_host(host)
    if page is None or server is None:
        return False
    if page[1:] == (server[0], server[1] or _DEFAULT_PORTS[page[0]]):
        return True
    return any(pattern.match(origin) for pattern in ALLOWED_ORIGINS)


def _foreign_embed(host: str) -> bool:
    """Whether another site's page embeds or fetches this address without an Origin.

    Opening the app through a link there is fine: the page that opens is ours.
    Referer names an allowed page; a foreign one can hide it, never forge it.
    Without the label (plain http anywhere but localhost, 127.x.x.x and [::1];
    scripts) or with ``same-site`` (a sibling subdomain) the request is served.
    """
    if request.headers.get("Sec-Fetch-Site", "").lower() != "cross-site":
        return False
    if (request.headers.get("Sec-Fetch-Mode"), request.headers.get("Sec-Fetch-Dest")) == (
        "navigate", "document"
    ):
        return False
    page = re.match(r"[^/]*//[^/?#]*", request.headers.get("Referer", ""))
    return page is None or not _origin_allowed(page[0], host)


@app.before_request
def _refuse_foreign_requests():
    host = request.headers.get("Host", "")
    if not _host_allowed(host):
        return jsonify({"error": (
            f"This server does not answer to the host name {host!r}. Open it as localhost; from another "
            "machine use this one's IP address, or list its name in RMC_TOOLKITS_ALLOWED_HOSTS."
        )}), 403
    origin = request.headers.get("Origin")
    if origin is not None and not _origin_allowed(origin, host):
        return jsonify({"error": (
            f"Pages from {origin!r} may not call this server. To allow them, list the origin in "
            "RMC_TOOLKITS_ALLOWED_ORIGINS."
        )}), 403
    if origin is None and _foreign_embed(host):
        return jsonify({"error": (
            "Pages of another site may not embed this server's files. To allow one, list its origin "
            "in RMC_TOOLKITS_ALLOWED_ORIGINS."
        )}), 403
    return None


@app.after_request
def _limit_framing(response):
    response.headers["Content-Security-Policy"] = FRAME_POLICY
    return response


DATA_ROOT = Path(os.environ.get("RMC_TOOLKITS_DATA_ROOT", PROJECT_ROOT)).expanduser().resolve()
SELECTED_DATA_ROOTS: set[Path] = set()
SUPPORTED_PATTERNS = (
    "*.csv", "*.log", "*.rmc6f", "Frac*.txt", "scale_ft.*", "stog_input.dat",
    "*.inp", "*.sq", "*.dat",
)
MAX_STRUCTURE_POINTS = 1_000_000


def _is_inside_root(candidate: Path, root: Path) -> bool:
    return candidate == root or root in candidate.parents


def _resolve_inside_root(raw_path: str | None) -> Path:
    if raw_path is not None and not isinstance(raw_path, str):
        raise ValueError(f"path must be a string, got {type(raw_path).__name__}")
    candidate = Path(raw_path or ".").expanduser()
    if not candidate.is_absolute():
        candidate = DATA_ROOT / candidate
    resolved = candidate.resolve()
    allowed_roots = (DATA_ROOT, *SELECTED_DATA_ROOTS)
    if not any(_is_inside_root(resolved, root) for root in allowed_roots):
        allowed = ", ".join(str(root) for root in allowed_roots)
        raise PermissionError(f"Path is outside configured data roots: {allowed}")
    return resolved


def _json_object() -> dict:
    """The request's JSON body as a dict ({} when absent); anything else is a 400."""
    try:
        payload = request.get_json(silent=True)
    except RecursionError:  # e.g. 5000 nested arrays: bad input, not a server failure
        raise ValueError("request body is nested too deeply") from None
    if payload is None:
        return {}
    if not isinstance(payload, dict):
        raise ValueError(f"request body must be a JSON object, got {type(payload).__name__}")
    return payload


def _payload_text(payload: dict, key: str, default: str | None = None) -> str | None:
    """A string field of a JSON body (``default`` when absent/null); a non-string is a 400."""
    value = payload.get(key)
    if value is None:
        return default
    if not isinstance(value, str):
        raise ValueError(f"{key} must be a string, got {type(value).__name__}")
    return value


def _choose_folder(initial_dir: Path) -> Path | None:
    if platform.system() == "Darwin":
        osascript = shutil.which("osascript") or "/usr/bin/osascript"
        if not Path(osascript).exists():
            raise FileNotFoundError("macOS folder picker is unavailable: osascript was not found")

        escaped_initial_dir = str(initial_dir).replace('"', '\\"')
        script = (
            'POSIX path of (choose folder with prompt "Select an RMCProfile run folder" '
            f'default location POSIX file "{escaped_initial_dir}")'
        )
        result = subprocess.run(
            [osascript, "-e", script],
            check=False,
            capture_output=True,
            text=True,
        )
        if result.returncode != 0:
            return None
        return Path(result.stdout.strip()).expanduser().resolve()

    import tkinter as tk
    from tkinter import filedialog

    root = tk.Tk()
    root.withdraw()
    root.attributes("-topmost", True)
    try:
        selected = filedialog.askdirectory(
            initialdir=str(initial_dir),
            title="Select an RMCProfile run folder",
            mustexist=True,
        )
    finally:
        root.destroy()

    return Path(selected).expanduser().resolve() if selected else None


def _nearest_existing_directory(path: Path) -> Path:
    current = path if path.is_dir() else path.parent
    while not current.exists() or not current.is_dir():
        if current == current.parent:
            return DATA_ROOT
        current = current.parent
    return current


def _file_payload(path: Path, kind: str = "file") -> dict[str, object]:
    payload = {
        "name": path.name,
        "path": str(path),
        "type": kind,
        "plotKind": detect_plot_kind(path) if kind == "file" else None,
    }
    try:
        stat = path.stat()
        payload["modified"] = stat.st_mtime
        payload["size"] = stat.st_size if kind == "file" else None
    except OSError:
        payload["modified"] = None
        payload["size"] = None
    return payload


def _find_rmc6f(directory: Path) -> Path:
    """The run's configuration: the ``.rmc6f`` itself, or the one
    :func:`rmc_toolkits.parsers.find_run_configuration` picks in a folder --
    the rule rmc-triplets and the browser chooser apply too."""
    if directory.is_file() and directory.suffix == ".rmc6f":
        return directory
    return find_run_configuration(directory)


def _require_usable_rmc6f(rmc6f_path: Path, target: Path) -> None:
    """Raise a FileNotFoundError that lists every candidate when none is usable."""
    if rmc6f_problem(rmc6f_path) is None:
        return
    directory = target if target.is_dir() else rmc6f_path.parent
    candidates = sorted(directory.glob("*.rmc6f")) if target.is_dir() else [rmc6f_path]
    listing = ", ".join(f"{path.name} ({rmc6f_problem(path)})" for path in candidates)
    raise FileNotFoundError(f"No usable .rmc6f file in {directory}: {listing}")


def _sample_atoms_by_site(atoms: list[dict], max_points: int) -> tuple[list[dict], int]:
    if len(atoms) <= max_points:
        return atoms, 1

    # Legacy coords-only atoms carry no reference number; they form one group
    # (key None), sorted after the numbered sites.
    by_reference: dict[int | None, list[dict]] = {}
    for atom in atoms:
        by_reference.setdefault(atom["reference_number"], []).append(atom)

    quota = max(1, max_points // len(by_reference))
    sampled: list[dict] = []
    for reference_number in sorted(by_reference, key=lambda ref: (ref is None, ref or 0)):
        group = by_reference[reference_number]
        stride = max(1, len(group) // quota)
        sampled.extend(group[::stride][:quota])

    return sampled[:max_points], max(1, len(atoms) // max_points)


def _clean_axis_label(label: str) -> str:
    normalized = label.strip()
    if normalized == "Q":
        return "Q (Å^{-1})"
    if normalized in ("r", "R"):
        return "r (Å)"
    return (
        normalized.replace("(A^-1)", "(Å^{-1})")
        .replace("(A^{-1})", "(Å^{-1})")
        .replace("(A)", "(Å)")
    )


# --- Request parameter parsing ------------------------------------------------
# Every numeric query-string or JSON parameter goes through _number(). It
# rejects anything that is not a finite number (text, lists, objects, booleans,
# NaN, +-inf), non-integral values for integer parameters, and values outside
# the parameter's documented range, by raising ValueError naming the parameter.
# Every route maps ValueError to HTTP 400, so a bad value never reaches an
# engine that would answer 200 with bare NaN/Infinity tokens (invalid JSON for
# a browser) or with a silently empty map. Grid sizes are clamped (not
# rejected) to the same limits the engines apply. The accepted ranges are
# listed with the endpoints in docs/REFERENCE.md. The analysis routes' limits
# (the constants below, MAX_CLUSTER_WINDOW and the triplets caps) and the
# browser worker's copies of them are one request contract,
# web_app/frontend/src/__tests__/fixtures/analysis_requests.json, replayed
# against both (tests/test_analysis_requests.py); change them together.

KDE_GRID_CLAMP = (16, 400)  # kde.kde_slice clamps to the same range
KDE_MAX_LEVELS = 64
PCA_GRID_CLAMP = (8, 128)  # pca_kde.pca_kde_volume clamps to the same range
MAX_ORIENTATION_SMOOTHING = 64  # neighbour-diffusion passes (the UI offers 0-12)


def _number(
    raw,
    name: str,
    *,
    integer: bool = False,
    gt: float | None = None,
    ge: float | None = None,
    lt: float | None = None,
    le: float | None = None,
    clamp: tuple[int, int] | None = None,
) -> float | int:
    """Parse one request value as a finite number and check its range."""
    if isinstance(raw, bool) or not isinstance(raw, (int, float, str)):
        raise ValueError(f"{name} must be a number, got {raw!r}")
    try:
        value = float(raw)
    except (ValueError, OverflowError):
        raise ValueError(f"{name} must be a number, got {raw!r}") from None
    if not math.isfinite(value):
        raise ValueError(f"{name} must be a finite number, got {raw!r}")
    if integer:
        if not value.is_integer():
            raise ValueError(f"{name} must be an integer, got {raw!r}")
        value = int(value)
    if gt is not None and not value > gt:
        raise ValueError(f"{name} must be > {gt:g}, got {value:g}")
    if ge is not None and not value >= ge:
        raise ValueError(f"{name} must be >= {ge:g}, got {value:g}")
    if lt is not None and not value < lt:
        raise ValueError(f"{name} must be < {lt:g}, got {value:g}")
    if le is not None and not value <= le:
        raise ValueError(f"{name} must be <= {le:g}, got {value:g}")
    if clamp is not None:
        value = min(max(value, clamp[0]), clamp[1])
    return value


def _query_number(name: str, default, **rules):
    """A numeric query-string argument; missing or blank means ``default``."""
    raw = request.args.get(name)
    if raw is None or not raw.strip():
        return default
    return _number(raw, name, **rules)


def _build_order_response(payload):
    """JSON response with the payload's keys in the order they were built.

    The app's provider sorts object keys, which loses an order that means
    something: ``/api/structure``'s ``elementCounts`` lists the species in the
    order the .rmc6f first lists them (RMCProfile's atom-type order, the order
    the partial g(r) columns name the pairs), as the browser's
    ``structureFromRmc6f`` does, and the Copilot's run context labels the
    partial weights in that order (``Ta-Se``, never ``Se-Ta`` for one runtime
    only). Otherwise the same strict JSON: non-finite data become ``null``.
    """
    provider = app.json
    return app.response_class(f"{provider.dumps(payload, sort_keys=False)}\n", mimetype=provider.mimetype)


def _strict_result_response(payload):
    """JSON response for a computed numeric result; NaN/Infinity is a ValueError (400).

    Finite but extreme parameters (a bandwidth of 1e-200, an extent of 1e300)
    pass the range checks yet make the float64 kernels underflow or overflow.
    Such a result is an error, not data: never a 200 with bare NaN tokens
    (invalid JSON for a browser) nor with nulls (a silently empty map).

    The check calls the stdlib encoder with ``allow_nan=False`` itself instead
    of going through ``app.json``, so it holds whatever JSON provider the app
    installs -- including one that writes non-finite floats as ``null`` (the
    right policy for a masked *data series*, the wrong one for a computed
    density). The provider still supplies ``default`` for non-JSON types.
    """
    provider = app.json
    try:
        body = json.dumps(
            payload,
            allow_nan=False,
            default=getattr(provider, "default", None),
            ensure_ascii=getattr(provider, "ensure_ascii", True),
            sort_keys=getattr(provider, "sort_keys", True),
        )
    except ValueError:
        raise ValueError(
            "the result contains NaN or Infinity for these parameters (an extreme "
            "bandwidth, scale or extent?); use less extreme values"
        ) from None
    return app.response_class(f"{body}\n", mimetype=getattr(provider, "mimetype", "application/json"))


def _require_finite_basis(basis: list[dict]) -> None:
    """Refuse an average-structure basis that holds NaN or Infinity (ValueError -> 400).

    The rest of ``/api/structure`` is data, where a non-finite point reaches the
    browser as ``null``. The basis is a computed result -- the space-group finder,
    the CIF export and the Copilot's symmetry tools read it -- so, like every
    computed result (``_strict_result_response``), it is refused rather than nulled:
    a coordinate or lattice vector so large that folding it overflows.
    """
    try:
        json.dumps(basis, allow_nan=False)
    except ValueError:
        raise ValueError(
            "the average-structure basis is not finite (a coordinate or lattice vector too "
            "large to fold into the unit cell); check the .rmc6f"
        ) from None


# --- Parsed-file caches ----------------------------------------------------------
# Parsing a 50k-atom .rmc6f takes about a second, so the analysis routes keep
# small LRU caches of parsed files. Every cache is keyed on the file signature
# below, never on st_mtime alone: sshfs/SFTP mounts, `scp -p` and rsync from a
# coarse filesystem report whole-second mtimes, so a half-written file and the
# finished one can share an mtime -- and a parse of the half-written file would
# then be served until the server restarted.


def _file_signature(path: str | Path) -> tuple[int, int, int, int]:
    """Freshness key of a file: ``(st_mtime_ns, st_ctime_ns, st_size, st_ino)``.

    The size catches a completed write, the inode an atomic replace (write a
    temporary file, then rename), and the ctime -- set by the kernel on every
    write or utime, never by the writer -- a same-size rewrite whose mtime was
    reset (``scp -p``, ``rsync -t``) on a filesystem with sub-second ctimes.
    """
    stat = os.stat(path)
    return (stat.st_mtime_ns, stat.st_ctime_ns, stat.st_size, stat.st_ino)


class SourceChangedError(RuntimeError):
    """The source file kept changing while it was being read (HTTP 409)."""


class _FileCache:
    """Thread-safe LRU of values parsed from one file, keyed on its signature.

    ``get`` re-takes the signature after loading and stores the value only if
    the file did not change during the read. A file that changed is read once
    more under its new signature; if it changes again (a writer still busy),
    ``SourceChangedError`` is raised -- a torn read is never cached or served.
    Storing a fresh entry drops the entries of older signatures of that path.
    """

    def __init__(self, maxsize: int):
        self.maxsize = maxsize
        self._entries: OrderedDict = OrderedDict()
        self._lock = threading.Lock()

    def get(self, path: str | Path, params: tuple, load):
        path = str(path)
        for _attempt in range(2):
            signature = _file_signature(path)
            key = (path, signature, params)
            with self._lock:
                if key in self._entries:
                    self._entries.move_to_end(key)
                    return self._entries[key]
            value = load()
            if _file_signature(path) != signature:
                continue
            with self._lock:
                for stale in [k for k in self._entries if k[0] == path and k[1] != signature]:
                    del self._entries[stale]
                self._entries[key] = value
                while len(self._entries) > self.maxsize:
                    self._entries.popitem(last=False)
            return value
        raise SourceChangedError(
            f"{Path(path).name} changed while it was being read (it is probably still "
            "being written); retry in a moment"
        )

    def clear(self) -> None:
        with self._lock:
            self._entries.clear()


_POSITIONS_CACHE = _FileCache(16)  # /api/kde/slice: per (file, element)
_SITES_CACHE = _FileCache(8)  # /api/pca/sites, /api/pca/kde, /api/pca/orientation
_TRIPLETS_CACHE = _FileCache(16)  # /api/triplets: per (file, every parameter)
_CLUSTERS_CACHE = _FileCache(16)  # /api/clusters: per (file, element, window)
_DISTORTION_CACHE = _FileCache(16)  # /api/distortion: per (file, every engine argument)
_SCALING_CACHE = _FileCache(8)  # /api/scaling/*: per (data file, config, mode, a, b, sigma)
_FT_UNCERTAINTY_CACHE = _FileCache(8)  # /api/plot/data (xPDF): per (transform file, its companions' signatures)
_RIPPLES_CACHE = _FileCache(8)  # /api/ripples: per (first fit file, every file the call may read, the arguments)

#: At most this many fit files per /api/ripples call.
MAX_RIPPLE_FILES = 16


def _companion_signatures(ft_path: Path) -> tuple:
    """Signatures of the files beside a transform that its error ribbon may read.

    ``<stem>.dat``, the input file it names, ``<stem>_XFQ<n>.csv``,
    ``<stem>_FQ<n>.csv`` and ``<stem>_PDFpartials.csv`` (None for an absent
    one): the cache key beside the transform's own signature, so a changed
    companion is read again.
    """
    match = FT_FILE_RE.match(ft_path.name)
    if not match:
        return ()
    stem, number = match.group(1), int(match.group(2))
    folder = ft_path.parent
    paths = [folder / f"{stem}.dat", folder / f"{stem}_XFQ{number}.csv", folder / f"{stem}_FQ{number}.csv",
             folder / f"{stem}_PDFpartials.csv"]
    try:
        dataset = xray_dataset(run_datasets(paths[0].read_text(encoding="utf-8-sig", errors="replace")), number)
    except OSError:
        dataset = None
    if dataset and dataset.get("file"):
        paths.append(folder / dataset["file"].replace("\\", "/"))

    def signature(path: Path):
        try:
            return (str(path), _file_signature(_resolve_inside_root(str(path))))
        except (OSError, ValueError):  # absent, or outside the data roots (PermissionError)
            return (str(path), None)

    return tuple(signature(path) for path in paths)


def _ft_uncertainty(ft_path: Path) -> dict:
    """The xPDF plot's ``uncertainty``: ft_uncertainty_for_run, cached; a failure is its payload, never a 500.

    The input file the run's ``.dat`` names is read only inside the data roots
    (``_resolve_inside_root``); a path outside them reads as absent.
    """
    def load():
        return ft_uncertainty_for_run(ft_path, resolve=lambda path: _resolve_inside_root(str(path)))

    try:
        return _FT_UNCERTAINTY_CACHE.get(ft_path, _companion_signatures(ft_path), load)
    except Exception as exc:  # an unreadable companion, a torn read: say so on the plot
        return ft_failure(f"could not compute the error ribbon: {exc}")


def _xpdf_sigma(labels: list[str], data: np.ndarray) -> dict | None:
    """The σ column of an xPDF CSV for its experimental series, or None.

    ``{column, series, values}``: a header naming an uncertainty
    (``file_sigma_column``), never a column the fit's roles read as the model or
    the data, and only when clean (``usable_sigma``'s rule: finite and > 0 where
    r and G are). Mirrors ``xpdfSigma()`` in browserData.js.
    """
    column = file_sigma_column(labels)
    roles = rwp_columns(labels, len(data))
    if column is None or roles is None or column in roles or column >= len(data):
        return None
    experimental = roles[1]
    usable = np.isfinite(data[0]) & np.isfinite(data[experimental])
    values = data[column]
    if not np.all(np.isfinite(values[usable])) or np.any(values[usable] <= 0):
        return None
    return {"column": column, "series": experimental, "values": values}


@app.route("/api/health", methods=["GET"])
def health():
    return jsonify({"status": "ok", "dataRoot": str(DATA_ROOT)})


@app.route("/api/files", methods=["GET"])
def list_files():
    try:
        directory = _resolve_inside_root(request.args.get("dir", "."))
        if not directory.exists() or not directory.is_dir():
            return jsonify({"error": "Directory not found"}), 404

        paths: dict[Path, dict[str, object]] = {}
        for item in sorted(directory.iterdir(), key=lambda path: path.name.lower()):
            if item.is_dir() and not item.name.startswith("."):
                paths[item] = _file_payload(item, "directory")

        for pattern in SUPPORTED_PATTERNS:
            for item in directory.glob(pattern):
                if item.is_file():
                    paths[item] = _file_payload(item)

        files = sorted(paths.values(), key=lambda item: (item["type"] != "directory", item["name"].lower()))
        return jsonify({"root": str(DATA_ROOT), "currentPath": str(directory), "files": files})
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except ValueError as exc:  # e.g. an embedded NUL byte in the path
        return jsonify({"error": str(exc)}), 400
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


@app.route("/api/dialog/folder", methods=["POST"])
def choose_folder():
    try:
        payload = _json_object()
        initial_dir = _resolve_inside_root(payload.get("dir", "."))
        if initial_dir.is_file():
            initial_dir = initial_dir.parent
        initial_dir = _nearest_existing_directory(initial_dir)

        selected = _choose_folder(initial_dir)
        if selected is None:
            return jsonify({"error": "Folder selection cancelled"}), 400
        if not selected.exists() or not selected.is_dir():
            return jsonify({"error": "Selected path is not a folder"}), 400

        SELECTED_DATA_ROOTS.add(selected)
        return jsonify({"path": str(selected), "name": selected.name})
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except ValueError as exc:
        return jsonify({"error": str(exc)}), 400
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


@app.route("/api/plot", methods=["GET"])
def plot_file():
    try:
        path = _resolve_inside_root(request.args.get("path"))
        if not path.exists() or not path.is_file():
            return jsonify({"error": "File not found"}), 404

        result = make_plot(path)
        image = io.BytesIO(plot_to_png(result))
        return send_file(
            image,
            mimetype="image/png",
            download_name=f"{path.stem}.png",
        )
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:  # unparsable / unsupported file (UnicodeDecodeError included)
        return jsonify({"error": str(exc)}), 400
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


@app.route("/api/plot/metadata", methods=["GET"])
def plot_metadata():
    try:
        path = _resolve_inside_root(request.args.get("path"))
        if not path.exists() or not path.is_file():
            return jsonify({"error": "File not found"}), 404
        if detect_plot_kind(path) is None:
            return jsonify({"error": f"Unsupported plot file type: {path.name}"}), 400
        result = make_plot(path)
        metadata = {"kind": result.kind, "title": result.title, "metrics": result.metrics}
        close_plot(result)
        return jsonify(metadata)
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:  # unparsable file (UnicodeDecodeError included)
        return jsonify({"error": str(exc)}), 400
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


@app.route("/api/plot/data", methods=["GET"])
def plot_data():
    try:
        path = _resolve_inside_root(request.args.get("path"))
        if not path.exists() or not path.is_file():
            return jsonify({"error": "File not found"}), 404

        kind = detect_plot_kind(path)
        if kind is None:
            return jsonify({"error": f"Unsupported plot file type: {path.name}"}), 400

        metadata_result = make_plot(path)
        metadata = {"kind": metadata_result.kind, "title": metadata_result.title, "metrics": metadata_result.metrics}
        close_plot(metadata_result)

        if kind == "r_value":
            log = read_chi_log(related_r_value_logs(path))
            chi_r = log.chi_r
            _, series_label = chi_history_labels(log.column)
            return jsonify(
                {
                    **metadata,
                    "xLabel": "Time steps",
                    "yLabel": CHI_HISTORY_Y_LABEL,
                    "chiColumn": log.chi_column,
                    # Every chi^2 term and their total, for the Copilot and the
                    # watchdog (the chart draws `series` only); null without terms.
                    "chiTerms": chi_terms_payload(log),
                    "series": [
                        {
                            "label": series_label,
                            "x": list(range(len(chi_r))),
                            # Non-finite chi^2 rows stay in the series (null in JSON).
                            "y": chi_history_ln(chi_r).tolist(),
                        }
                    ],
                }
            )

        if kind == "stog":
            data = read_stog(path)
            return jsonify(
                {
                    **metadata,
                    "xLabel": "r (Å)" if path.name.endswith(".gr") else "Q (Å^{-1})",
                    "yLabel": stog_function_label(path.name),
                    "series": [{"label": path.name, "x": data[0].tolist(), "y": data[1].tolist()}],
                }
            )

        series = read_exafs_csv(path) if kind in ("exafs_q", "exafs_r") else read_rmc_csv(path)
        x_values = series.data[0].tolist()
        # An xPDF file's own σ column is its experimental series' error bar, not a curve.
        file_sigma = _xpdf_sigma(series.labels, series.data) if kind == "xpdf" else None
        payload_series = []
        for idx, label in enumerate(series.labels[1:], start=1):
            if idx < len(series.data):
                if file_sigma and idx == file_sigma["column"]:
                    continue
                entry = {"label": label.strip() or f"Series {idx}", "x": x_values, "y": series.data[idx].tolist()}
                if file_sigma and idx == file_sigma["series"]:
                    entry["sigma"] = file_sigma["values"].tolist()
                payload_series.append(entry)

        # One label source for Flask, the PNGs and (mirrored) the browser:
        # F(Q) for *_FQn.csv, partial g(r) for PDFpartials, from the file's headers.
        _, y_label = series_titles(kind, path.name, series.labels)
        x_label = series.labels[0] if series.labels else "x"
        if kind == "exafs_q":
            x_label = "k (Å^{-1})"
        elif kind in ("exafs_r", "xpdf", "npdf", "pdf_partials"):
            x_label = "r (Å)"
        elif kind in ("xray_sq", "neutron_sq"):
            x_label = "Q (Å^{-1})"
        elif kind == "bragg":
            x_label = "ToF (µs)" if bragg_is_tof(series.labels[0] if series.labels else None) else "Q (Å^{-1})"
        else:
            x_label = _clean_axis_label(x_label)

        payload = {**metadata, "xLabel": x_label, "yLabel": y_label, "series": payload_series}
        if kind == "xpdf" and FT_FILE_RE.match(path.name):
            # The G(r) error ribbon (rmc_toolkits.ft_uncertainty): σ(r) propagated from the
            # input F(Q)'s σ, or why there is none. The browser computes the same payload
            # for a picked folder (ftUncertaintyRun.js).
            payload["uncertainty"] = _ft_uncertainty(path)
        return jsonify(payload)
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:  # unparsable file (UnicodeDecodeError included)
        return jsonify({"error": str(exc)}), 400
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


def _name_on_disk(path: Path) -> str:
    """The name of the file ``path`` opens: a case-insensitive disk (macOS, Windows)
    finds ``FRAC_A.TXT`` under ``Frac_a.txt``. ``path``'s own name when there is none."""
    if not path.exists():
        return path.name
    names = os.listdir(path.parent)
    if path.name in names:
        return path.name

    def folded(name: str) -> str:
        return unicodedata.normalize("NFC", name).casefold()

    return next((name for name in names if folded(name) == folded(path.name)), path.name)


@app.route("/api/convert/frac", methods=["POST"])
def convert_frac():
    try:
        payload = _json_object()
        source = _resolve_inside_root(payload.get("path"))
        if source.suffix != ".rmc6f":
            return jsonify({"error": "Expected a .rmc6f file"}), 400

        output_raw = _payload_text(payload, "outputPath")
        output = _resolve_inside_root(output_raw) if output_raw else None
        # Checked on the resolved path, so a link cannot lead to another file.
        if output is not None and not fnmatchcase(output.name, "Frac*.txt"):
            raise ValueError(f"outputPath must name a Frac*.txt file, got {output.name!r}")
        existing = _name_on_disk(output or source.with_name(f"Frac_coord_{source.stem}.txt"))
        if not fnmatchcase(existing, "Frac*.txt"):
            raise ValueError(f"the output would replace {existing!r}, which is not a Frac*.txt file")
        # The shared .rmc6f grammar's report: atom lines skipped (a torn or
        # partial file) are named, never silently left out of the Frac file.
        report = Rmc6fParseReport()
        out_path = write_frac_from_rmc6f(
            source,
            output_path=output,
            overwrite=_payload_bool(payload, "overwrite", False),
            report=report,
        )
        return jsonify({"path": str(out_path), "name": out_path.name, "parseWarning": report.warning()})
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileExistsError as exc:
        return jsonify({"error": str(exc)}), 409
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:
        return jsonify({"error": str(exc)}), 400
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


@app.route("/api/structure", methods=["GET"])
def structure():
    try:
        target = _resolve_inside_root(request.args.get("dir", "."))
        max_points = _query_number(
            "maxPoints", MAX_STRUCTURE_POINTS, integer=True, clamp=(100, MAX_STRUCTURE_POINTS)
        )
        rmc6f_path = _find_rmc6f(target)
        _require_usable_rmc6f(rmc6f_path, target)
        lattice_vectors, supercell = read_cell_vectors(rmc6f_path)
        moves = read_moves_metadata(rmc6f_path)

        # Same line grammar as the browser parser (rmc6f.js): full-layout and
        # legacy coords-only atoms both count; non-finite / unparsed lines are
        # reported, and zero parsed atoms is an error naming what was found.
        atoms, parse_report = parse_rmc6f_atoms(rmc6f_path, include_coords_only=True)
        index_sets: dict[str, set[int]] = {}
        for atom in atoms:
            if atom["reference_number"] is not None:
                index_sets.setdefault(atom["element"], set()).add(int(atom["reference_number"]))
        atom_indices = {element: sorted(indices) for element, indices in index_sets.items()}
        # The average-structure basis (one site per reference number, with its
        # moments) from this same read of the file, as structureFromRmc6f adds
        # it in the browser: the Detected SG card, its CIF export and the
        # Copilot's symmetry tools exist for a server folder too. Above the
        # space-group finder's cap nothing can use it (the card says "not
        # analysed"), so only its size is sent -- the page shows that state from it.
        sites = basis_site_count(atoms)
        if sites > MAX_BASIS_SITES:
            basis = None
            basis_omitted = {"sites": sites, "cap": MAX_BASIS_SITES}
        else:
            basis = structure_basis(atoms, lattice_vectors, supercell)
            _require_finite_basis(basis)
            basis_omitted = None
        sampled, stride = _sample_atoms_by_site(atoms, max_points)
        points = []
        counts: dict[str, int] = {}
        for atom in atoms:
            counts[atom["element"]] = counts.get(atom["element"], 0) + 1
        for atom in sampled:
            # Fold the box coordinate into one unit cell; subtracting the cell
            # index first only removes an integer, so coords-only atoms fold too.
            unit_cell = (atom["coords"] * supercell) % 1.0
            points.append(
                {
                    "element": atom["element"],
                    "referenceNumber": atom["reference_number"],
                    "boxX": float(atom["coords"][0]),
                    "boxY": float(atom["coords"][1]),
                    "boxZ": float(atom["coords"][2]),
                    "x": float(unit_cell[0]),
                    "y": float(unit_cell[1]),
                    "z": float(unit_cell[2]),
                }
            )

        # In build order: elementCounts (and atomIndices, and each basis row's
        # elementCounts) list the species in the order the .rmc6f first lists
        # them, as structureFromRmc6f builds them in the browser.
        return _build_order_response(
            {
                "source": str(rmc6f_path),
                "totalAtoms": len(atoms),
                "sampledAtoms": len(points),
                "sampleStride": stride,
                "elements": sorted(counts.keys()),
                "elementCounts": counts,
                "atomIndices": atom_indices,
                "supercell": supercell.tolist(),
                "latticeVectors": lattice_vectors.tolist(),
                "basis": basis,
                "basisOmitted": basis_omitted,
                "moves": moves,
                "parseReport": parse_report.to_dict(),
                "parseWarning": parse_report.warning(),
                # Site and cell labels that do not fit the positions: [] or sentences.
                "labelWarnings": label_warnings(atoms, lattice_vectors, supercell),
                "points": points,
            }
        )
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:
        return jsonify({"error": str(exc)}), 400
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


def _require_kde_atoms(rmc6f_path: Path, element: str | None) -> None:
    """Explain an empty KDE selection as a 400 instead of an all-zero map.

    Runs only when the selection is empty, so a normal request never pays for
    it: no parseable atom at all is ``parse_rmc6f_atoms``' ValueError (naming
    what was found), and an element the file lacks is named with the ones it has.
    """
    atoms, _ = parse_rmc6f_atoms(rmc6f_path, include_coords_only=True)
    available = sorted({atom["element"] for atom in atoms})
    if element is not None and element not in available:
        raise ValueError(f"Unknown element {element!r}; available: {', '.join(available)}")


def _cached_positions(rmc6f_path: Path, element: str | None) -> UnitCellPositions:
    return _POSITIONS_CACHE.get(
        rmc6f_path, (element,), lambda: load_unit_cell_positions(str(rmc6f_path), element=element)
    )


SLICE_ORIENTATIONS = {
    "a": {"normal": (1.0, 0.0, 0.0), "u": (0.0, 1.0, 0.0), "v": (0.0, 0.0, 1.0)},
    "b": {"normal": (0.0, 1.0, 0.0), "u": (1.0, 0.0, 0.0), "v": (0.0, 0.0, 1.0)},
    "c": {"normal": (0.0, 0.0, 1.0), "u": (1.0, 0.0, 0.0), "v": (0.0, 1.0, 0.0)},
}


def _bw_argument(raw: str | None, default: str = "scott") -> str | float:
    """Bandwidth query arg: the names 'scott'/'silverman', else a positive finite number."""
    if raw is None or not str(raw).strip():
        return default
    name = str(raw).strip().lower()
    if name in ("scott", "silverman"):
        return name
    try:
        return _number(raw, "bw", gt=0.0)
    except ValueError:
        raise ValueError(
            f"bw must be 'scott', 'silverman' or a positive finite number, got {raw!r}"
        ) from None


def _slice_orientation_from_request():
    orientation = (request.args.get("orientation") or "c").lower()
    if orientation in SLICE_ORIENTATIONS:
        config = SLICE_ORIENTATIONS[orientation]
        return orientation, config["normal"], config["u"], config["v"]

    # A zero normal is rejected by kde._plane_basis (ValueError -> 400).
    normal = (
        _query_number("nx", 0.0),
        _query_number("ny", 0.0),
        _query_number("nz", 1.0),
    )
    u_axis, v_axis = _custom_slice_frame(normal)
    return "custom", normal, u_axis, v_axis


_FRAME_KEYS = ("ux", "uy", "uz", "vx", "vy", "vz")
_FRAME_TOLERANCE = 1e-6


def _custom_slice_frame(normal) -> tuple[tuple | None, tuple | None]:
    """The in-plane axes (u, v) a custom slice is drawn in, as the page sends them.

    StructurePage sends the frame its Slab In Cell panel, its panel aspect and
    the browser worker use (``makeFreePlaneBasis``); without it the library's
    default frame (``kde._orthogonal_axis``) is used, which for normals such as
    (1 1 0) or (1 0 1) is the page's rotated by 90 degrees. All six components
    or none; u and v must be non-zero, orthogonal to the normal and to each
    other (a 400 otherwise, never a silently re-projected frame).
    """
    raw = {key: request.args.get(key) for key in _FRAME_KEYS}
    given = [key for key, value in raw.items() if value is not None and value.strip()]
    if not given:
        return None, None
    if len(given) != len(_FRAME_KEYS):
        missing = [key for key in _FRAME_KEYS if key not in given]
        raise ValueError(f"ux/uy/uz/vx/vy/vz are required together; missing {', '.join(missing)}")
    values = [_number(raw[key], key) for key in _FRAME_KEYS]
    u, v = np.asarray(values[:3], dtype=float), np.asarray(values[3:], dtype=float)
    n = np.asarray(normal, dtype=float)
    n_norm = float(np.linalg.norm(n))
    if n_norm <= 1e-12:
        return None, None  # the zero normal is rejected by kde._plane_basis
    n = n / n_norm
    for name, axis in (("u", u), ("v", v)):
        length = float(np.linalg.norm(axis))
        if not length > 1e-12:
            raise ValueError(f"{name} must be a non-zero 3D vector")
        if abs(float(np.dot(axis / length, n))) > _FRAME_TOLERANCE:
            raise ValueError(f"{name} must be orthogonal to the slice normal (in the slice plane)")
    if abs(float(np.dot(u / np.linalg.norm(u), v / np.linalg.norm(v)))) > _FRAME_TOLERANCE:
        raise ValueError("u and v must be orthogonal")
    return tuple(u.tolist()), tuple(v.tolist())


@app.route("/api/kde/slice", methods=["GET"])
def kde_slice_endpoint():
    try:
        target = _resolve_inside_root(request.args.get("dir", "."))
        rmc6f_path = _find_rmc6f(target)

        # Element names are case-insensitive, as on /api/pca/* and /api/triplets
        # (the parser capitalizes them: 'se' and 'SE' are Se).
        element = (request.args.get("element") or "").strip()
        element = None if element.lower() in ("", "all") else element.capitalize()

        orientation, normal, u_axis, v_axis = _slice_orientation_from_request()

        # z and dz arrive as fractions of the projection range along the slice
        # normal. Keep the KDE slice in fractional coordinates so non-orthogonal
        # cells can be projected through the actual cell basis in the frontend.
        # z is clamped to [0, 1] by the engine (echoed back as "center").
        z_frac = _query_number("z", 0.5)
        dz_frac = _query_number("dz", 0.08, gt=0.0, le=1.0)
        bw = _query_number("bw", 0.03, gt=0.0)
        grid = _query_number("grid", 120, integer=True, clamp=KDE_GRID_CLAMP)
        levels = _query_number("levels", 8, integer=True, ge=0, le=KDE_MAX_LEVELS)
        log = request.args.get("log", "false").lower() in ("1", "true", "yes")

        positions = _cached_positions(rmc6f_path, element)
        if positions.fractional_positions.shape[0] == 0:
            _require_kde_atoms(rmc6f_path, element)
        cell_lengths = positions.cell_lengths

        result = oriented_kde_slice(
            positions.fractional_positions,
            center=z_frac,
            thickness=dz_frac,
            normal=normal,
            u_axis=u_axis,
            v_axis=v_axis,
            bw=bw,
            grid=grid,
            log=log,
            n_levels=levels,
        )
        result["cellLengths"] = cell_lengths.tolist()
        result["unitVectors"] = positions.unit_vectors.tolist()
        result["orientation"] = orientation
        result["source"] = str(rmc6f_path)
        result["element"] = element or "all"
        return _strict_result_response(result)
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:  # includes numpy.linalg.LinAlgError
        return jsonify({"error": str(exc)}), 400
    except OverflowError:
        # A finite but huge bw passes _number(); forming the kernel bw**2 * C
        # then overflows a Python float. Bad input, not a server failure.
        return jsonify(
            {"error": "the kernel overflows for this bw (an extreme bandwidth); use a smaller bw"}
        ), 400
    except SourceChangedError as exc:
        return jsonify({"error": str(exc)}), 409
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


def _cached_site_displacements(rmc6f_path: Path) -> SiteDisplacements:
    # Looked up at call time (not bound here) so tests can intercept the loader.
    return _SITES_CACHE.get(rmc6f_path, (), lambda: load_site_displacements(str(rmc6f_path)))


@app.route("/api/pca/sites", methods=["GET"])
def pca_sites_endpoint():
    """Anisotropic displacement tensor + thermal ellipsoid for every site.

    One cheap batched pass over the whole configuration; the frontend uses it to
    populate the site picker and the per-site ellipsoid summary table.
    """
    try:
        target = _resolve_inside_root(request.args.get("dir", "."))
        rmc6f_path = _find_rmc6f(target)
        probability = _query_number("probability", 0.5, gt=0.0, lt=1.0)
        sites = _cached_site_displacements(rmc6f_path)
        ellipsoids = site_ellipsoids(sites, probability=probability)
        return jsonify(
            {
                "source": str(rmc6f_path),
                "referenceNumbers": sites.reference_numbers.tolist(),
                # Every species present, including the minority species of a
                # mixed-occupancy site (site labels carry only the majority).
                "elements": sites.species,
                "totalAtoms": int(sites.counts.sum()),
                "latticeVectors": sites.lattice_vectors.tolist(),
                "supercell": sites.supercell.tolist(),
                "probability": probability,
                "sites": ellipsoids,
                # Atom lines the shared .rmc6f grammar skipped (non-finite
                # coordinates, unparsed lines, a header count mismatch), or
                # null for a clean file -- a dropped atom is never silent.
                "parseWarning": sites.parse_warning,
                "labelWarnings": list(sites.label_warnings),
            }
        )
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:
        # Bad input (no parseable atom, probability outside (0, 1)): a clear
        # 400 naming the problem, not a 500.
        return jsonify({"error": str(exc)}), 400
    except SourceChangedError as exc:
        return jsonify({"error": str(exc)}), 409
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


@app.route("/api/pca/kde", methods=["GET"])
def pca_kde_endpoint():
    """PCA-aligned 3D KDE volume for one site (or one element's pooled sites)."""
    try:
        target = _resolve_inside_root(request.args.get("dir", "."))
        rmc6f_path = _find_rmc6f(target)

        reference_number = _query_number("referenceNumber", None, integer=True)
        element = request.args.get("element") or None
        if element in ("", "all"):
            element = None
        bw = _bw_argument(request.args.get("bw"))
        bw_scale = _query_number("bwScale", 1.0, gt=0.0)
        grid = _query_number("grid", 48, integer=True, clamp=PCA_GRID_CLAMP)
        extent = _query_number("extent", 3.0, gt=0.0)
        probability = _query_number("probability", 0.5, gt=0.0, lt=1.0)

        sites = _cached_site_displacements(rmc6f_path)
        result = site_pca_kde(
            sites,
            reference_number=reference_number,
            element=element,
            bw=bw,
            bw_scale=bw_scale,
            grid=grid,
            extent=extent,
            cubic_box=request.args.get("cubicBox", "false").lower() in ("1", "true", "yes"),
            probability=probability,
            projections=request.args.get("projections", "true").lower() in ("1", "true", "yes"),
        )
        result["labelWarnings"] = list(sites.label_warnings)
        result["source"] = str(rmc6f_path)
        return _strict_result_response(result)
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:
        return jsonify({"error": str(exc)}), 400
    except SourceChangedError as exc:
        return jsonify({"error": str(exc)}), 409
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


# Work budget for one /api/triplets request (same constant as the browser
# worker's): an over-budget spec is a 400 before any angle is formed.
TRIPLETS_MAX_ANGLES = APP_MAX_ANGLES


@app.route("/api/triplets", methods=["GET"])
def triplets_endpoint():
    """Bond-angle (triplet) summary of the run's configuration.

    Params: end1/apex/end2 (elements, apex central), r12Min/r12Max and the
    optional r23Min/r23Max windows (angstrom, inclusive), binWidth (degrees).
    Payload shape is defined by rmc_toolkits.triplets.bond_angle_summary and
    mirrored by the browser worker's 'triplets' request. Both boundaries apply
    the same caps (the engine itself is unrestricted for library/CLI use):
    rmax <= 15 A bounds the neighbour search, binWidth >= 0.05 deg the
    response size, and TRIPLETS_MAX_ANGLES -- the engine's APP_MAX_ANGLES,
    checked against the exact angle count before any angle is formed -- the
    angles formed, which grow ~rmax^6 and which the rmax cap does not bound.
    That also bounds the pairing work, except for A = C with two distinct
    windows: there every pair of the combined bond list is a candidate, so
    the work can exceed the angle count (docs/algorithms/bond-geometry.md,
    Step 8).
    """
    try:
        target = _resolve_inside_root(request.args.get("dir", "."))
        rmc6f_path = _find_rmc6f(target)

        def window(min_key, max_key, fallback=None):
            raw_min, raw_max = request.args.get(min_key), request.args.get(max_key)
            # Blank (empty or whitespace) is missing, exactly as in the browser
            # worker -- never a 0 A bound.
            missing = [
                key
                for key, raw in ((min_key, raw_min), (max_key, raw_max))
                if raw is None or not raw.strip()
            ]
            if len(missing) == 2 and fallback is not None:
                return fallback
            if missing:
                raise ValueError(f"{min_key}/{max_key} are required together; missing {missing[0]}")
            bounds = _number(raw_min, min_key), _number(raw_max, max_key)
            if bounds[1] > 15.0:
                raise ValueError(f"{max_key} is capped at 15 A for API requests, got {bounds[1]}")
            return bounds

        window12 = window("r12Min", "r12Max")
        window23 = window("r23Min", "r23Max", fallback=window12)
        bin_width = _query_number("binWidth", 1.0)
        if bin_width < 0.05:
            raise ValueError(f"binWidth is capped at >= 0.05 deg for API requests, got {bin_width}")
        params = (
            # Normalized here so 'se' and 'Se' share one cache entry.
            request.args.get("end1", "").strip().capitalize(),
            request.args.get("apex", "").strip().capitalize(),
            request.args.get("end2", "").strip().capitalize(),
            *window12,
            *window23,
            bin_width,
            TRIPLETS_MAX_ANGLES,
        )
        # The uncached file entry point, memoized under the file-signature
        # cache. `params` is both that cache key and the engine's argument
        # list, so every engine argument -- a work budget included -- belongs
        # in it (TripletsWorkBudgetTests guards this).
        result = dict(
            _TRIPLETS_CACHE.get(
                rmc6f_path,
                params,
                lambda: bond_angle_summary_from_file(str(rmc6f_path), *params),
            )
        )
        result["source"] = str(rmc6f_path)
        return jsonify(result)
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:
        return jsonify({"error": str(exc)}), 400
    except SourceChangedError as exc:
        return jsonify({"error": str(exc)}), 409
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


# A cluster's bonds are first-shell distances; a wider window only links every
# atom of the element into one network (the browser worker's MAX_CLUSTER_WINDOW).
MAX_CLUSTER_WINDOW = 8.0


@app.route("/api/clusters", methods=["GET"])
def clusters_endpoint():
    """Cluster distortion of one element's finite clusters against a shuffle null.

    Params: element, rMin and rMax (the bond window in angstrom that links the
    element's atoms into clusters in the average structure; rMax <= 8).
    Payload shape is defined by rmc_toolkits.clusters.cluster_distortion and
    mirrored by the browser worker's 'clusters' request.
    """
    try:
        target = _resolve_inside_root(request.args.get("dir", "."))
        rmc6f_path = _find_rmc6f(target)
        element = (request.args.get("element") or "").strip().capitalize()
        r_min = _query_number("rMin", None, ge=0.0)
        r_max = _query_number("rMax", None, gt=0.0, le=MAX_CLUSTER_WINDOW)
        missing = [name for name, value in (("element", element), ("rMin", r_min), ("rMax", r_max)) if value in (None, "")]
        if missing:
            raise ValueError(f"{', '.join(missing)} required")
        sites = _cached_site_displacements(rmc6f_path)
        result = dict(
            _CLUSTERS_CACHE.get(
                rmc6f_path,
                (element, r_min, r_max),
                lambda: cluster_distortion(sites, element, (r_min, r_max)),
            )
        )
        result["source"] = str(rmc6f_path)
        return _strict_result_response(result)
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:
        return jsonify({"error": str(exc)}), 400
    except SourceChangedError as exc:
        return jsonify({"error": str(exc)}), 409
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


# A polyhedron's bonds are first-shell distances (the browser worker's
# MAX_DISTORTION_WINDOW), and the bonds one request may hold are the engine's
# APP_MAX_BONDS, counted before any is stored (the worker's budget too).
MAX_DISTORTION_WINDOW = 8.0
DISTORTION_MAX_BONDS = APP_MAX_BONDS


@app.route("/api/distortion", methods=["GET"])
def distortion_endpoint():
    """Polyhedral distortion of one centre element's coordination polyhedra.

    Params: centre and ligand (elements, case-insensitive), rMin and rMax (the
    bond window in angstrom, inclusive; rMax <= 8). Payload shape is defined
    by rmc_toolkits.distortion.polyhedral_distortion (Baur's DI, Robinson's
    quadratic elongation and bond-angle variance over the configuration's
    polyhedra and the average structure's) and mirrored by the browser
    worker's 'distortion' request.
    """
    try:
        target = _resolve_inside_root(request.args.get("dir", "."))
        rmc6f_path = _find_rmc6f(target)
        centre = (request.args.get("centre") or "").strip().capitalize()
        ligand = (request.args.get("ligand") or "").strip().capitalize()
        r_min = _query_number("rMin", None, ge=0.0)
        r_max = _query_number("rMax", None, gt=0.0, le=MAX_DISTORTION_WINDOW)
        missing = [
            name
            for name, value in (("centre", centre), ("ligand", ligand), ("rMin", r_min), ("rMax", r_max))
            if value is None or value == ""
        ]
        if missing:
            raise ValueError(f"{', '.join(missing)} required")
        # The cache key is the engine's argument list, the work budget included.
        params = (centre, ligand, r_min, r_max, DISTORTION_MAX_BONDS)
        result = dict(
            _DISTORTION_CACHE.get(
                rmc6f_path,
                params,
                lambda: polyhedral_distortion_from_file(str(rmc6f_path), *params),
            )
        )
        result["source"] = str(rmc6f_path)
        return _strict_result_response(result)
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:
        return jsonify({"error": str(exc)}), 400
    except SourceChangedError as exc:
        return jsonify({"error": str(exc)}), 409
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


def _folder_signatures(folders) -> tuple:
    """The signature of every file in the folders (and their autoscale/): what a ripple call may read."""
    out = []
    for folder in folders:
        for directory in (folder, folder / "autoscale"):
            if not directory.is_dir():
                continue
            for item in sorted(directory.iterdir(), key=lambda path: path.name):
                if item.is_file():
                    try:
                        out.append((str(item), _file_signature(str(item))))
                    except OSError:
                        out.append((str(item), None))
    return tuple(out)


@app.route("/api/ripples", methods=["GET"])
def ripples_endpoint():
    """Fourier termination ripples of a run's fitted datasets (rmc_toolkits.ripples.ripples_for_run).

    Params: path (repeated; the run's fit files: <stem>_FT_XFQ<n>.csv,
    _PDF<n>.csv, _Xray_PDF<n>.csv, _FQ<n>.csv, _SQ<n>.csv, one folder), qmax,
    qmin and window (none | lorch: the caller's word on a real-space dataset
    whose files do not give its transform). The input files a .dat names are
    read only inside the data roots. Payload shape: ripples_for_run's
    ``{datasets}``, mirrored by the browser's src/ripplesRun.js
    (ripples_fixture.json).
    """
    try:
        raw_paths = request.args.getlist("path")
        if not raw_paths:
            raise ValueError("path required")
        if len(raw_paths) > MAX_RIPPLE_FILES:
            raise ValueError(f"at most {MAX_RIPPLE_FILES} paths")
        paths = [_resolve_inside_root(raw) for raw in raw_paths]
        for path in paths:
            if not path.is_file():
                raise FileNotFoundError(f"{path.name} not found")
            if dataset_file(path.name) is None:
                raise ValueError(f"{path.name} is not a fit file the ripple check reads")
        if len({path.parent for path in paths}) != 1:
            raise ValueError("the paths must be in one folder")
        qmax = _query_number("qmax", None, gt=0.0, le=200.0)
        qmin = _query_number("qmin", None, ge=0.0, le=200.0)
        if qmin is not None and qmax is not None and not qmax > qmin:
            raise ValueError("qmax must exceed qmin")
        window = (request.args.get("window") or "").strip().lower() or None
        if window not in (None, "none", "lorch"):
            raise ValueError("window must be none or lorch")
        params = (
            tuple(str(path) for path in paths), _folder_signatures({path.parent for path in paths}), qmax, qmin, window,
        )
        result = _RIPPLES_CACHE.get(
            paths[0],
            params,
            lambda: ripples_for_run(
                paths, qmax=qmax, qmin=qmin, window=window, resolve=lambda path: _resolve_inside_root(str(path)),
            ),
        )
        return _strict_result_response(result)
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:
        return jsonify({"error": str(exc)}), 400
    except SourceChangedError as exc:
        return jsonify({"error": str(exc)}), 409
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


@app.route("/api/modulations", methods=["GET"])
def modulations_endpoint():
    """Displacement power at every wavevector of the supercell's cell grid.

    Params: element (optional; every element when absent). Payload shape is
    defined by rmc_toolkits.modulations.displacement_modulations and mirrored
    by the browser worker's 'modulations' request.
    """
    try:
        target = _resolve_inside_root(request.args.get("dir", "."))
        rmc6f_path = _find_rmc6f(target)
        element = (request.args.get("element") or "").strip() or None
        if element is not None and element.lower() == "all":
            element = None
        sites = _cached_site_displacements(rmc6f_path)
        result = displacement_modulations(sites, element)
        result["source"] = str(rmc6f_path)
        return _strict_result_response(result)
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:
        return jsonify({"error": str(exc)}), 400
    except SourceChangedError as exc:
        return jsonify({"error": str(exc)}), 409
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


@app.route("/api/pca/orientation", methods=["GET"])
def pca_orientation_endpoint():
    """Hex-binned solid-angle histogram of one site's displacement directions.

    Same site selection as /api/pca/kde (referenceNumber, or element for pooled
    sites); the binning and output are documented in rmc_toolkits.orientation.
    """
    try:
        target = _resolve_inside_root(request.args.get("dir", "."))
        rmc6f_path = _find_rmc6f(target)

        reference_number = _query_number("referenceNumber", None, integer=True)
        element = request.args.get("element") or None
        if element in ("", "all"):
            element = None
        # frequency's [1, 64] range is enforced by orientation.goldberg_tiling.
        frequency = _query_number("frequency", None, integer=True)
        min_amplitude = _query_number("minAmplitude", 0.0, ge=0.0)
        min_amplitude_quantile = _query_number("minAmplitudeQuantile", 0.0, ge=0.0, lt=1.0)
        smoothing = _query_number(
            "smoothing", 0, integer=True, ge=0, le=MAX_ORIENTATION_SMOOTHING
        )

        sites = _cached_site_displacements(rmc6f_path)
        result = site_orientation_histogram(
            sites,
            reference_number=reference_number,
            element=element,
            frequency=frequency,
            weight=request.args.get("weight", "count"),
            min_amplitude=min_amplitude,
            min_amplitude_quantile=min_amplitude_quantile,
            smoothing=smoothing,
            frame=request.args.get("frame", "cartesian"),
            geometry=request.args.get("geometry", "true").lower() in ("1", "true", "yes"),
        )
        result["source"] = str(rmc6f_path)
        result["parseWarning"] = sites.parse_warning
        result["labelWarnings"] = list(sites.label_warnings)
        return _strict_result_response(result)
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except ValueError as exc:
        return jsonify({"error": str(exc)}), 400
    except SourceChangedError as exc:
        return jsonify({"error": str(exc)}), 409
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


# --- Auto StoG scaling API ---------------------------------------------------
# Thin HTTP face over rmc_toolkits.scaling; file writing is shared with the
# rmc-autoscale CLI so API outputs are identical to a CLI/classic-stog session.


def _payload_float(payload: dict, key: str, **rules) -> float | None:
    """A numeric JSON-body field (see ``_number``); missing, null or blank is None."""
    value = payload.get(key)
    if value is None or (isinstance(value, str) and not value.strip()):
        return None
    return _number(value, key, **rules)


_TRUE_WORDS = ("1", "true", "yes", "on")
_FALSE_WORDS = ("0", "false", "no", "off")


def _payload_bool(payload: dict, key: str, default: bool) -> bool:
    """A boolean JSON-body field: true/false, 0/1, or the words 1/true/yes/on and
    0/false/no/off (any case); missing, null or blank is ``default``. Anything
    else is a 400 naming the field -- never coerced ('maybe' used to read as
    false and {"a": 1} as true)."""
    value = payload.get(key)
    if value is None or (isinstance(value, str) and not value.strip()):
        return default
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)) and value in (0, 1):
        return bool(value)
    if isinstance(value, str):
        word = value.strip().lower()
        if word in _TRUE_WORDS:
            return True
        if word in _FALSE_WORDS:
            return False
    raise ValueError(f"{key} must be a boolean (true/false), got {value!r}")


def _resolve_scaling_source(payload: dict):
    """Resolve the request source into (inp, inp_path, data_path, header)."""
    source = _resolve_inside_root(payload.get("path"))
    if not source.exists() or not source.is_file():
        raise FileNotFoundError(f"Source file not found: {source}")
    kind = (_payload_text(payload, "kind") or "auto").lower()
    inp = None
    inp_path = None
    looks_like_inp = source.suffix == ".inp" or "input" in source.name.lower()
    if kind == "inp" or (kind == "auto" and looks_like_inp):
        try:
            inp = read_stog_inp(source)
            inp_path = source
        except (ValueError, NotImplementedError):
            # A .inp is never an S(Q) file: its parse error is the answer (it
            # used to be re-read as data and reported as "data mode requires
            # qmin and qmax"). Other names containing "input" may be data.
            if kind == "inp" or source.suffix.lower() == ".inp":
                raise
    data_path = (source.parent / inp.data_file).resolve() if inp is not None else source
    if inp is not None and not any(
        _is_inside_root(data_path, root) for root in (DATA_ROOT, *SELECTED_DATA_ROOTS)
    ):
        raise PermissionError("stog input's data file lies outside the configured data roots")
    if not data_path.exists():
        raise FileNotFoundError(f"Data file not found: {data_path}")
    if not data_path.is_file():  # e.g. a stog.inp naming '.' as its data file
        raise FileNotFoundError(f"Data file is not a file: {data_path}")
    header: dict = {}
    try:
        header = read_dat_header(data_path)
    except OSError:
        pass
    return inp, inp_path, data_path, header


def _resolve_scaling_config(payload: dict, inp, header: dict) -> tuple[ScalingConfig, list[str]]:
    """The run's ScalingConfig and the coefficient warnings the CLI prints.

    The warnings are ``resolve_coefficients``' (e.g. a formula's <b^2> left
    unused because its <b>^2 disagrees with the configured one); the CLI
    prints them to stderr, the API returns them as ``warnings``.
    """
    def pick(key: str, fallback, **rules):
        value = _payload_float(payload, key, **rules)
        return fallback if value is None else value

    if inp is not None:
        qmin = pick("qmin", inp.qmin)
        qmax = pick("qmax", inp.qmax)
        rho0 = pick("rho0", inp.rho0)
        b_avg_sq = pick("bAvgSq", inp.b_avg_sq)
        r_cutoff = pick("rCutoff", inp.r_cutoff)
        rmax = pick("rmax", inp.rmax)
        nr = int(pick("nr", inp.nr, integer=True))
        lorch = _payload_bool(payload, "lorch", inp.lorch)
    else:
        qmin = _payload_float(payload, "qmin")
        qmax = _payload_float(payload, "qmax")
        if qmin is None or qmax is None:
            raise CliError("data mode requires qmin and qmax")
        rho0 = _payload_float(payload, "rho0")
        if rho0 is None:
            rho0 = header.get("number_density")
        if rho0 is None:
            mass_density = _payload_float(payload, "massDensity")
            formula_raw = (_payload_text(payload, "formula") or "").strip()
            if mass_density is not None and formula_raw:
                rho0 = number_density_from_mass_density(formula_raw, mass_density)
        if rho0 is None:
            raise CliError(
                "number density unknown: set rho0, or massDensity with formula, "
                "or use a data file with a NUMBER_DENSITY :: header"
            )
        b_avg_sq = _payload_float(payload, "bAvgSq")
        r_cutoff = pick("rCutoff", 1.0)
        rmax = pick("rmax", 50.0)
        nr = int(pick("nr", 5000, integer=True))
        lorch = _payload_bool(payload, "lorch", False)

    # One consistent source for <b>^2 and <b^2> (CLI parity): a formula's <b^2>
    # is never paired with a <b>^2 from another radiation/normalization.
    if _payload_float(payload, "bAvgSq") is not None:
        b_avg_sq_source = "bAvgSq"
    elif inp is not None:
        b_avg_sq_source = "stog.inp"
    else:
        b_avg_sq_source = None
    resolved = resolve_coefficients(
        b_avg_sq=b_avg_sq, b_avg_sq_source=b_avg_sq_source,
        b_sq_avg=_payload_float(payload, "bSqAvg"),
        formula=_payload_text(payload, "formula"),
    )
    b_avg_sq, b_sq_avg = resolved["b_avg_sq"], resolved["b_sq_avg"]
    if b_avg_sq is None:
        raise CliError("data mode requires <b>^2: set bAvgSq or formula")

    r0 = _payload_float(payload, "r0")
    if r0 is None and "min_distance" in header:
        r0 = float(header["min_distance"])
    if r0 is None and inp is not None:
        r0 = stog_inp_closest_approach(inp, float(r_cutoff))

    config = ScalingConfig(
        qmin=float(qmin),
        qmax=float(qmax),
        rho0=float(rho0),
        b_avg_sq=float(b_avg_sq),
        b_sq_avg=None if b_sq_avg is None else float(b_sq_avg),
        r_cutoff=float(r_cutoff),
        r0=r0,
        r_fit_min=_payload_float(payload, "rFitMin"),
        r_fit_max=_payload_float(payload, "rFitMax"),
        rmax=float(rmax),
        nr=nr,
        lorch=lorch,
        low_q_correction=_payload_bool(payload, "lowQCorrection", True),
        robust=_payload_bool(payload, "robust", True),
        c1_mode=(_payload_text(payload, "c1Mode") or "sweep").lower(),
        amplitude_criterion=(_payload_text(payload, "amplitude") or "density").lower(),
        despike=_payload_bool(payload, "despike", False),
    )
    config.r_fit_window  # validate eagerly with a clean 400
    return config, list(resolved["warnings"])


def _scaling_enforce_flag(payload: dict) -> bool | None:
    """The ``enforce`` flag, parsed ONCE as a tri-state (CLI ``--enforce`` parity).

    None (absent / empty: enforcement on by default), True, or False — with
    the same string forms as every other boolean of this API ("false", "0"
    and 0 are False).
    """
    if payload.get("enforce") in (None, ""):
        return None
    return _payload_bool(payload, "enforce", True)


def _resolve_scaling_enforcement(
    payload: dict, inp, enforce_flag: bool | None
) -> tuple[float, float, float] | None:
    """Explicit enforcement triple, mirroring ``scaling_cli._resolve_enforcement``.

    Returns None when enforcement is off (``enforce_flag is False``) or when no
    explicit cutoff exists (then the caller applies the automatic first-shell
    cutoff unless ``enforce_flag is False``).
    """
    window = payload.get("peakWindow")
    if window is not None and not (isinstance(window, (list, tuple)) and len(window) == 2):
        raise CliError("peakWindow must be a two-element list [rmin, rmax]")
    explicit_cutoff = _payload_float(payload, "enforceCutoff")
    if enforce_flag is False:
        if explicit_cutoff is not None or window is not None:
            raise CliError("enforce=false contradicts enforceCutoff/peakWindow")
        return None
    cutoff = explicit_cutoff
    if cutoff is None and inp is not None:
        cutoff = inp.peak_cutoff
    if cutoff is None:
        if window is not None:
            raise CliError("peakWindow requires enforceCutoff (or a stog input)")
        return None  # resolved post-run: the automatic first-shell cutoff
    if window is not None:
        peak_rmin = _number(window[0], "peakWindow[0]")
        peak_rmax = _number(window[1], "peakWindow[1]")
    elif inp is not None and explicit_cutoff is None:
        peak_rmin, peak_rmax = inp.peak_rmin, inp.peak_rmax
    else:
        peak_rmin = peak_rmax = cutoff
    return float(cutoff), float(peak_rmin), float(peak_rmax)


def _resolve_scaling_mode(payload: dict, inp) -> tuple[str, float, float]:
    mode = (_payload_text(payload, "mode") or "auto").lower()
    if mode not in ("auto", "manual"):
        raise CliError(f"mode must be 'auto' or 'manual', got {mode!r}")
    a = _payload_float(payload, "a")
    b = _payload_float(payload, "b")
    if mode == "manual":
        if a is None and inp is not None:
            a = inp.a
            if b is None:
                b = inp.b
        if a is None:
            raise CliError("manual mode requires a scale 'a' (or a stog input to take it from)")
        if not math.isfinite(float(a)) or float(a) == 0.0:
            # S_corr = a*S_meas + b: a = 0 discards the data (and the raw-S(Q)
            # series (S_corr - b)/a would be 0/0).
            raise ValueError(f"manual mode requires a finite, non-zero scale 'a', got {a}")
        if b is None:
            b = 0.0
        return mode, float(a), float(b)
    return mode, 0.0, 0.0


def _cached_scaling(data_path: Path, config: ScalingConfig, mode: str, a: float, b: float, use_sigma: bool):
    return _SCALING_CACHE.get(
        data_path,
        (config, mode, a, b, use_sigma),
        lambda: _compute_scaling(str(data_path), config, mode, a, b, use_sigma),
    )


def _compute_scaling(path_str: str, config: ScalingConfig, mode: str, a: float, b: float, use_sigma: bool):
    data = read_stog_xy(path_str)
    q, sq = data[0], data[1]
    sigma = None
    if use_sigma and data.shape[0] >= 3:
        sigma = usable_sigma(q, sq, data[2])  # shared CLI/page guard
    if mode == "manual":
        return scale_pipeline(q, sq, config, a, b)
    return autoscale(q, sq, config, sigma=sigma)


def _require_finite_scaling(result) -> None:
    """A scaling result with NaN/Infinity is a ValueError (400), never data.

    ``crop_sq`` drops non-finite input rows, so every output point comes from
    finite data: a non-finite ``a``/``b`` or series value means finite but
    extreme parameters (a manual ``a = b = 1e308``) overflowed float64. The
    app's JSON provider would write those as ``null`` -- a 200 with empty
    curves -- and /api/scaling/run would write them into the RMCProfile files.
    """
    arrays = (result.sq_scaled, result.sq_filtered, result.sq_ft, result.g_filtered,
              result.gk, result.d_r, result.fk)
    if not (math.isfinite(result.a) and math.isfinite(result.b)) or not all(
        np.isfinite(array).all() for array in arrays
    ):
        raise ValueError(
            f"the scaling result contains NaN or Infinity (a = {result.a:g}, b = {result.b:g}): "
            "the scale or offset is too extreme for float64 arithmetic"
        )


def _scaling_request(payload: dict, source=None):
    """Resolve, compute and annotate one scaling request.

    ``source`` is a ``_resolve_scaling_source(payload)`` result the caller
    already has (/api/scaling/run resolves it first, to check its output
    targets before any computation).
    """
    inp, inp_path, data_path, header = source or _resolve_scaling_source(payload)
    config, warnings = _resolve_scaling_config(payload, inp, header)
    enforce_flag = _scaling_enforce_flag(payload)
    enforcement = _resolve_scaling_enforcement(payload, inp, enforce_flag)
    if enforcement is not None:
        validate_enforcement(*enforcement, rmax=config.rmax)  # ValueError -> 400
    mode, a, b = _resolve_scaling_mode(payload, inp)
    use_sigma = _payload_bool(payload, "useSigma", True)
    result = _cached_scaling(data_path, config, mode, a, b, use_sigma)
    _require_finite_scaling(result)
    # The cached ScalingResult is shared by every identical request (and
    # request thread): annotate a per-request copy, never the cached object.
    from dataclasses import replace as _replace_result

    result = _replace_result(result, provenance=dict(result.provenance))
    # No explicit cutoff and enforcement not refused: enforce automatically
    # at the foot of the first shell (CLI-mirroring auto default).
    if enforcement is None and enforce_flag is not False:
        r0_detected = result.provenance.get("r0_detected")
        if r0_detected is None:
            r0_detected = detect_first_peak_onset(
                result.r, result.g_filtered, config.qmax,
                search_min=config.r_cutoff + 0.3,
            )
            if r0_detected is not None:
                result.provenance["r0_detected"] = float(r0_detected)
        cutoff = auto_enforcement_cutoff(
            result.r, result.g_filtered, config, onset=r0_detected
        )
        if cutoff is not None:
            enforcement = (cutoff,) * 3
    return inp, inp_path, data_path, header, config, enforcement, mode, result, warnings


def _header_payload(header: dict) -> dict:
    return {
        "title": header.get("title"),
        "numberDensity": header.get("number_density"),
        "minDistance": header.get("min_distance"),
    }


def _inp_payload(inp) -> dict | None:
    if inp is None:
        return None
    return {
        "a": inp.a,
        "b": inp.b,
        "qmin": inp.qmin,
        "qmax": inp.qmax,
        "rho0": inp.rho0,
        "bAvgSq": inp.b_avg_sq,
        "rCutoff": inp.r_cutoff,
        "rmax": inp.rmax,
        "nr": inp.nr,
        "lorch": inp.lorch,
        "dataFile": inp.data_file,
        "peakCutoff": inp.peak_cutoff,
        "peakRmin": inp.peak_rmin,
        "peakRmax": inp.peak_rmax,
    }


@app.route("/api/scaling/preview", methods=["POST"])
def scaling_preview():
    try:
        payload = _json_object()
        if _payload_bool(payload, "inspect", False):
            inp, inp_path, data_path, header = _resolve_scaling_source(payload)
            return jsonify(
                {
                    "source": str(inp_path or data_path),
                    "kind": "inp" if inp is not None else "data",
                    "dataFile": str(data_path),
                    "inp": _inp_payload(inp),
                    "header": _header_payload(header),
                }
            )

        inp, inp_path, data_path, header, config, enforcement, mode, result, warnings = (
            _scaling_request(payload)
        )
        summary = diagnostics_summary(result, config)
        sq_raw = (result.sq_scaled - result.b) / result.a
        if not np.isfinite(sq_raw).all():
            raise ValueError(
                f"the scaling result contains NaN or Infinity (a = {result.a:g}): "
                "the scale is too extreme for float64 arithmetic"
            )

        gk_enforced = dr_enforced = None
        if enforcement is not None:
            cutoff, peak_rmin, peak_rmax = enforcement
            g_final = first_peak_zero(
                result.r, result.g_filtered,
                cutoff=cutoff, peak_rmin=peak_rmin, peak_rmax=peak_rmax,
            )
            gk_array = g_to_gk(g_final, config.b_avg_sq)
            gk_enforced = gk_array.tolist()
            dr_enforced = gk_to_dr(result.r, gk_array, config.rho0).tolist()

        response = {
            "source": str(inp_path or data_path),
            "dataFile": str(data_path),
            "kind": "inp" if inp is not None else "data",
            "mode": mode,
            "inp": _inp_payload(inp),
            "header": _header_payload(header),
            # Coefficient warnings (resolve_coefficients), as the CLI prints them.
            "warnings": warnings,
            "result": {
                "a": result.a,
                "b": result.b,
                "converged": result.converged,
                "iterations": result.iterations,
                "lowRRms": result.low_r_rms,
                "c1TailMean": result.c1_tail_mean,
                "history": [list(item) for item in result.history],
            },
            "diagnostics": _json_safe(summary),
            "provenance": _json_safe(result.provenance),
            "enforcement": None
            if enforcement is None
            else dict(zip(("cutoff", "peakRmin", "peakRmax"), enforcement)),
            "guides": _json_safe(
                {
                    "asymptote": 1.0,
                    "gkLowR": -config.b_avg_sq,
                    "drSlope": -4.0 * math.pi * config.rho0 * config.b_avg_sq,
                    "s0Target": None
                    if config.b_sq_avg is None
                    else 1.0 - config.b_sq_avg / config.b_avg_sq,
                    "qTailMin": config.q_tail_min,
                    "rFitWindow": summary.get("r_fit_window", list(config.r_fit_window)),
                    "r0Detected": summary.get("r0_detected"),
                    "level": None if result.sweep is None else result.sweep.level,
                    "levelWindow": None
                    if result.sweep is None
                    else [result.sweep.q_lo, result.sweep.q_hi],
                }
            ),
            "series": {
                "q": result.q.tolist(),
                "sqRaw": sq_raw.tolist(),
                "sqScaled": result.sq_scaled.tolist(),
                "sqFiltered": result.sq_filtered.tolist(),
                "r": result.r.tolist(),
                "gk": result.gk.tolist(),
                "dr": result.d_r.tolist(),
                "gkEnforced": gk_enforced,
                "drEnforced": dr_enforced,
            },
        }
        return jsonify(response)
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except (CliError, ValueError, NotImplementedError) as exc:
        return jsonify({"error": str(exc)}), 400
    except SourceChangedError as exc:
        return jsonify({"error": str(exc)}), 409
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


@app.route("/api/scaling/run", methods=["POST"])
def scaling_run():
    try:
        payload = _json_object()
        source = _resolve_scaling_source(payload)
        inp, inp_path, data_path, _header = source

        # Output preflight BEFORE any computation (the CLI's order): distinct
        # targets, none a directory or an input, every folder creatable, all
        # inside the data roots. The shared writer then writes the family
        # through temporary files and renames it only when every write worked.
        from types import SimpleNamespace

        out_dir = _payload_text(payload, "outDir")
        args = SimpleNamespace(
            out_dir=str(_resolve_inside_root(out_dir)) if out_dir else None,
            out_stem=(_payload_text(payload, "outStem") or "").strip() or None,
            force=_payload_bool(payload, "force", False),
        )
        targets = _resolve_scaling_targets(args, inp, inp_path, data_path)
        for target in targets.values():
            if not any(
                _is_inside_root(target.resolve().parent, root) or target.resolve().parent == root
                for root in (DATA_ROOT, *SELECTED_DATA_ROOTS)
            ):
                raise PermissionError("Output directory is outside configured data roots")

        inp, inp_path, data_path, header, config, enforcement, mode, result, warnings = (
            _scaling_request(payload, source)
        )
        if mode == "auto":
            refuse_failed_fit(result)  # a <= 0 never becomes RMCProfile input (CLI parity)
        summary = diagnostics_summary(result, config)

        provenance_payload = {
            "tool": "rmc-autoscale (web API)",
            "source": str(inp_path or data_path),
            "data_file": str(data_path),
            "stog_inp_reference": None if inp is None else {"a": inp.a, "b": inp.b},
            "enforcement": None
            if enforcement is None
            else dict(zip(("cutoff", "peak_rmin", "peak_rmax"), enforcement)),
            "outputs": {key: str(path) for key, path in targets.items()},
            "diagnostics": summary,
            "provenance": result.provenance,
        }
        _write_outputs(result, config, targets, enforcement, provenance_payload)
        return jsonify(
            {
                "a": result.a,
                "b": result.b,
                "mode": mode,
                "outputs": {key: str(path) for key, path in targets.items()},
                "outDir": str(targets["provenance"].parent),
                "diagnostics": _json_safe(summary),
                "warnings": warnings,
            }
        )
    except PermissionError as exc:
        return jsonify({"error": str(exc)}), 403
    except FileNotFoundError as exc:
        return jsonify({"error": str(exc)}), 404
    except CliError as exc:
        status = 409 if "refusing to overwrite" in str(exc) else 400
        return jsonify({"error": str(exc)}), status
    except (ValueError, NotImplementedError) as exc:
        return jsonify({"error": str(exc)}), 400
    except SourceChangedError as exc:
        return jsonify({"error": str(exc)}), 409
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


# --- A run's 3D volumes (Volume Fit page) --------------------------------------
# The browser reads the files itself (volumeReader.js); this route only hands
# them over. It serves a measured volume and the <name>_calc.h5 RMCProfile
# writes beside it, never one without the other and no other file. A path is
# resolved, must lie inside the data roots, and is then opened from the root down
# without following a link, so a link put in its place meanwhile is refused. The
# checks after that are made on the opened file, which is also the one sent.

VOLUME_SUFFIXES = (".h5", ".hdf5", ".nx")
HDF5_SIGNATURE = b"\x89HDF\r\n\x1a\n"
MAX_CONTROL_BYTES = 1_000_000
VOLUME_BLOCK_BYTES = 1 << 20
# macOS and Linux; Windows has neither (_open_and_look_again).
OPENS_STEP_BY_STEP = {os.open, os.stat} <= os.supports_dir_fd and hasattr(os, "O_NOFOLLOW")


class _VolumeRefusal(Exception):
    """An answer in one sentence, which names nothing but what the caller sent."""

    def __init__(self, status: int, sentence: str):
        super().__init__(sentence)
        self.status = status


def _resolve_for_volume(raw: str | None) -> Path:
    """:func:`_resolve_inside_root`, which cannot tell where a loop of links lies:
    one outside the roots is a PermissionError as everything there is."""
    try:
        return _resolve_inside_root(raw)
    except (PermissionError, ValueError):
        raise
    except (OSError, RuntimeError):
        loop = Path(os.path.realpath(DATA_ROOT / Path(raw or ".").expanduser()))
        if not any(_is_inside_root(loop, root) for root in (DATA_ROOT, *SELECTED_DATA_ROOTS)):
            raise PermissionError("outside the data roots") from None
        raise


def _volume_folder(raw: str | None) -> Path:
    try:
        directory = _resolve_for_volume(raw)
        is_folder = directory.is_dir()
    except PermissionError:
        raise _VolumeRefusal(403, "The folder is outside the data folders of this server.") from None
    except ValueError:
        raise _VolumeRefusal(400, "The folder's name is not valid.") from None
    except (OSError, RuntimeError):  # a name too long, a loop of links
        is_folder = False
    if not is_folder:
        raise _VolumeRefusal(404, "Folder not found.")
    return directory


def _below_root(resolved: Path) -> tuple[Path, tuple[str, ...]]:
    root = next(each for each in (DATA_ROOT, *SELECTED_DATA_ROOTS) if _is_inside_root(resolved, each))
    return root, resolved.relative_to(root).parts


def _open_folder_step_by_step(root: Path, parts: tuple[str, ...]) -> int:
    """A descriptor of the folder ``parts`` below ``root``. Each folder is opened from
    the one before it and no link is followed, so it lies below ``root`` whatever
    is renamed or linked meanwhile. An OSError when a step is not there, or is a
    link by now."""
    # For passing through only (Linux, macOS): the folder need not be one that may be listed.
    flags = os.O_DIRECTORY | getattr(os, "O_PATH", getattr(os, "O_SEARCH", os.O_RDONLY))
    folder = os.open(root, flags)
    try:
        for part in parts:
            below = os.open(part, flags | os.O_NOFOLLOW, dir_fd=folder)
            os.close(folder)
            folder = below
    except BaseException:
        os.close(folder)
        raise
    return folder


def _open_step_by_step(root: Path, parts: tuple[str, ...]) -> int:
    """The same for a file; a ValueError when it is not a regular one."""
    if not parts:
        raise ValueError("the root itself")
    folder = _open_folder_step_by_step(root, parts[:-1])
    try:
        # Looked at first, for opening a device can have effects of its own; a pipe
        # put there since would block without O_NONBLOCK.
        mode = os.stat(parts[-1], dir_fd=folder, follow_symlinks=False).st_mode
        if stat.S_ISLNK(mode):  # put there since, or one that leads to itself
            raise FileNotFoundError(parts[-1])
        if stat.S_ISREG(mode):
            descriptor = os.open(parts[-1], os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=folder)
            if stat.S_ISREG(os.fstat(descriptor).st_mode):
                return descriptor
            os.close(descriptor)
        raise ValueError("not a regular file")
    finally:
        os.close(folder)


def _open_and_look_again(path: Path) -> int:
    """The same for a system without ``dir_fd`` (Windows): the opened file must be
    the one a second look at ``path`` finds inside the roots. Someone who can write
    there and swaps a link twice at the right moments can deceive it."""
    if not stat.S_ISREG(os.stat(path).st_mode):
        raise ValueError("not a regular file")
    descriptor = os.open(path, os.O_RDONLY | getattr(os, "O_BINARY", 0))
    if os.path.samestat(os.fstat(descriptor), os.stat(_resolve_inside_root(str(path)))):
        return descriptor
    os.close(descriptor)
    raise FileNotFoundError(path)


def _open_inside_roots(path: Path, name: str):
    """``path``, its links followed, opened for reading: a regular file inside the
    data roots, or a refusal naming ``name``. Nothing outside them is looked at."""
    try:
        resolved = _resolve_for_volume(str(path))
    except PermissionError:
        raise _VolumeRefusal(403, f"{name} is outside the data folders of this server.") from None
    except ValueError:
        raise _VolumeRefusal(400, f"{name} is not a valid name.") from None
    except (OSError, RuntimeError):  # a loop of links
        raise _VolumeRefusal(404, f"{name} was not found.") from None
    try:
        if OPENS_STEP_BY_STEP:
            descriptor = _open_step_by_step(*_below_root(resolved))
        else:
            descriptor = _open_and_look_again(resolved)
    except PermissionError:
        raise _VolumeRefusal(403, f"{name} may not be read.") from None
    except ValueError:
        raise _VolumeRefusal(400, f"{name} is not a file.") from None
    except OSError:
        raise _VolumeRefusal(404, f"{name} was not found.") from None
    return os.fdopen(descriptor, "rb")


def _file_names(directory: Path) -> set[str]:
    """The names of the files in ``directory``, a resolved folder inside the roots."""
    if not OPENS_STEP_BY_STEP:
        return {item.name for item in directory.iterdir() if item.is_file()}
    folder = _open_folder_step_by_step(*_below_root(directory))
    try:
        listed = os.open(".", os.O_RDONLY | os.O_DIRECTORY, dir_fd=folder)
        try:
            with os.scandir(listed) as items:
                return {item.name for item in items if item.is_file()}
        finally:
            os.close(listed)
    finally:
        os.close(folder)


def _volume_listing(directory: Path) -> dict:
    """The run's control file, and the names of the volumes in the folder itself."""
    try:
        names = _file_names(directory)
    except PermissionError:
        raise _VolumeRefusal(403, "The folder may not be read.") from None
    except OSError:  # gone, or a link by now
        raise _VolumeRefusal(404, "Folder not found.") from None
    files = {name for name in names if name.lower().endswith(VOLUME_SUFFIXES)}
    for name in names:  # a text volume and its result
        result = f"{name[:-4]}_calc.dat"
        if name.lower().endswith((".dat", ".txt")) and result in names:
            files |= {name, result}

    control = None
    try:
        path = _find_rmc6f(directory).with_suffix(".dat")
        with _open_inside_roots(path, path.name) as handle:
            raw = handle.read(MAX_CONTROL_BYTES + 1)
        too_large = len(raw) > MAX_CONTROL_BYTES
        control = {
            "name": path.name,
            # "utf-8", not "utf-8-sig": a byte-order mark is a part of the first word for RMCProfile.
            "text": None if too_large else raw.decode("utf-8", errors="replace"),
            "problem": f"{path.name} is larger than 1 MB, so it was not read." if too_large else None,
        }
    except (OSError, _VolumeRefusal):  # no model, or no control file beside it
        pass
    return {"control": control, "files": sorted(files)}


def _volume_pair(directory: Path, name: str) -> dict:
    """``{"data": handle, "calc": handle}`` of the volume ``name`` below ``directory``, both checked."""
    if not name or len(name) > 4096 or "\0" in name or "\\" in name or name.startswith("~") or Path(name).is_absolute():
        raise _VolumeRefusal(400, "The volume must be named by its path below the run folder.")
    stem, suffix = os.path.splitext(name)
    if suffix.lower() not in VOLUME_SUFFIXES:
        raise _VolumeRefusal(400, f"{name} is not the name of a measured volume (.h5, .hdf5 or .nx).")
    handles: dict = {}
    try:
        for part, each in (("data", name), ("calc", f"{stem}_calc.h5")):
            handles[part] = _open_inside_roots(directory / each, each)
            if handles[part].read(len(HDF5_SIGNATURE)) != HDF5_SIGNATURE:
                raise _VolumeRefusal(400, f"{each} is not an HDF5 file, or it is still being written.")
            handles[part].seek(0)
        return handles
    except BaseException:
        for handle in handles.values():
            handle.close()
        raise


def _whole_or_broken(handle, name: str):
    """The file's bytes. Its last block goes out only if the file did not change
    meanwhile: otherwise the answer ends short of its Content-Length, which a
    browser reports as a failed download."""
    def state():
        found = os.fstat(handle.fileno())
        return found.st_size, found.st_mtime_ns

    before = state()
    left = before[0]
    while left:
        block = handle.read(min(VOLUME_BLOCK_BYTES, left))
        left -= len(block)
        if not block or (not left and state() != before):
            raise SourceChangedError(f"{name} changed while it was being sent")
        yield block


@app.route("/api/volume", methods=["GET"])
def volume_endpoint():
    """A run's 3D volumes: what there is, or the bytes of one file of a pair.

    ``dir`` alone: ``{control: {name, text, problem} | null, files}``, the control
    file of the model the server opens (``<stem>.dat``, at most 1 MB, decoded
    with its byte-order mark) and the names of the volumes in that folder, not
    below it. With ``data``, a volume's path below ``dir`` as the control file
    names it, and ``part`` (``data`` or ``calc``): that file.
    """
    try:
        directory = _volume_folder(request.args.get("dir"))
        name, part = request.args.get("data"), request.args.get("part")
        if name is None:
            response = jsonify(_volume_listing(directory))
        else:
            if part not in ("data", "calc"):
                raise _VolumeRefusal(400, "part must be data or calc.")
            handles = _volume_pair(directory, name)
            handle = handles.pop(part)
            for other in handles.values():
                other.close()
            response = app.response_class(_whole_or_broken(handle, name), mimetype="application/octet-stream")
            response.content_length = os.fstat(handle.fileno()).st_size
            response.call_on_close(handle.close)
        response.headers["Cache-Control"] = "no-store"
        return response
    except _VolumeRefusal as exc:
        return jsonify({"error": str(exc)}), exc.status
    except Exception:  # its text may name a path
        return jsonify({"error": "The volumes of this folder could not be read."}), 500


def _is_api_path(path: str) -> bool:
    return path == "/api" or path.startswith("/api/")


@app.errorhandler(404)
def _not_found(error):
    """JSON for an unknown /api/* path; the SPA (or the build hint) elsewhere.

    ``static_url_path=""`` registers ``/<path:filename>`` for the built assets,
    and that rule matches before :func:`serve_frontend`, so without this
    handler an unknown API path (or a client-side route) got Flask's HTML 404.
    """
    if _is_api_path(request.path):
        return jsonify({"error": f"API endpoint not found: {request.path}"}), 404
    if request.method == "GET":
        index = Path(app.static_folder or FRONTEND_DIST) / "index.html"
        if index.exists():
            return send_from_directory(index.parent, "index.html")
        return jsonify(
            {
                "error": "Frontend build not found",
                "hint": "Run `npm run build` in web_app/frontend or use the Dockerfile.",
            }
        ), 404
    return jsonify({"error": f"Not found: {request.path}"}), 404


@app.errorhandler(405)
def _method_not_allowed(error):
    """JSON for a wrong method on an /api/* route (keeps the Allow header)."""
    if not _is_api_path(request.path):
        return error
    allowed = sorted(getattr(error, "valid_methods", None) or [])
    response = jsonify(
        {"error": f"{request.method} is not allowed on {request.path}"
         + (f"; use {', '.join(allowed)}" if allowed else "")}
    )
    response.status_code = 405
    if allowed:
        response.headers["Allow"] = ", ".join(allowed)
    return response


@app.route("/", defaults={"path": ""})
@app.route("/<path:path>")
def serve_frontend(path: str):
    if path.startswith("api/"):
        return jsonify({"error": "API endpoint not found"}), 404

    static_folder = Path(app.static_folder or FRONTEND_DIST)
    requested = static_folder / path
    if path and requested.is_file():
        return send_from_directory(static_folder, path)

    index = static_folder / "index.html"
    if index.exists():
        return send_from_directory(static_folder, "index.html")

    return jsonify(
        {
            "error": "Frontend build not found",
            "hint": "Run `npm run build` in web_app/frontend or use the Dockerfile.",
        }
    ), 404


# --- Development server (python web_app/backend/app.py) ----------------------
# Loopback and debug off unless the environment opts in: the Werkzeug
# interactive debugger executes arbitrary Python for anyone who can reach it,
# and the data API reads every file under the data roots. Network hosting
# goes through gunicorn (the Dockerfile), never through this block.

DEFAULT_HOST = "127.0.0.1"
DEFAULT_PORT = 5000


def server_settings(environ=None) -> tuple[str, int, bool]:
    """``(host, port, debug)`` for the development server, from the environment.

    - ``RMC_TOOLKITS_HOST``: bind address (default ``127.0.0.1``, this machine
      only; ``0.0.0.0`` listens on every interface).
    - ``PORT`` (hosting providers), else ``RMC_TOOLKITS_PORT``, else 5000.
    - ``RMC_TOOLKITS_DEBUG``: ``1``/``true``/``yes``/``on`` enables Flask
      debug mode (reloader + interactive debugger); off by default.

    A malformed value is a ValueError naming the variable, never a guess.
    """
    environ = os.environ if environ is None else environ
    host = _bind_host(environ) or DEFAULT_HOST

    port_name = "PORT" if (environ.get("PORT") or "").strip() else "RMC_TOOLKITS_PORT"
    raw_port = (environ.get(port_name) or "").strip()
    if raw_port:
        port = _port_number(raw_port)
        if port is None:
            raise ValueError(f"{port_name} must be a port number (1-65535), got {raw_port!r}")
    else:
        port = DEFAULT_PORT

    raw_debug = (environ.get("RMC_TOOLKITS_DEBUG") or "").strip().lower()
    if raw_debug in _TRUE_WORDS:
        debug = True
    elif not raw_debug or raw_debug in _FALSE_WORDS:
        debug = False
    else:
        raise ValueError(
            "RMC_TOOLKITS_DEBUG must be one of 1/true/yes/on or 0/false/no/off, "
            f"got {environ.get('RMC_TOOLKITS_DEBUG')!r}"
        )
    return host, port, debug


def _is_loopback(host: str) -> bool:
    return host in ("localhost", "::1") or host.startswith("127.")


def startup_message(host: str, port: int, debug: bool) -> str:
    """The one-line startup notice: where the server listens and whether debug is on."""
    shown = f"[{host}]" if ":" in host else host
    opened = "localhost" if host in ("0.0.0.0", "::") else shown
    reach = (
        "this machine only"
        if _is_loopback(host)
        else ("every network interface" if host in ("0.0.0.0", "::") else "the network")
    )
    line = (
        f"rmc-toolkits backend: open http://{opened}:{port}/ (listening on {shown}:{port}, {reach}; "
        f"debug {'ON' if debug else 'off'}; data root {DATA_ROOT})"
    )
    if debug and not _is_loopback(host):
        line += (
            "\nWARNING: debug mode exposes the Werkzeug interactive debugger, which runs "
            "arbitrary code, to the network. Never enable RMC_TOOLKITS_DEBUG on a "
            "network-reachable server."
        )
    return line


if __name__ == "__main__":
    try:
        _host, _port, _debug = server_settings()
    except ValueError as exc:
        _stop_on_bad_setting(exc)
    print(startup_message(_host, _port, _debug), flush=True)
    app.run(debug=_debug, host=_host, port=_port)
