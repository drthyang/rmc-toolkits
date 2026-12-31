// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import React, { useContext, useMemo, useState } from 'react';
import { foldNotes, foldStructure, FOLD_RANGE, isFolded, NO_FOLD, onlyKind, sharedKinds } from '../cellFold';
import { conventionalCell, describeSymmetry, LADDER_TOL_MAX, LADDER_TOL_RANGE, toleranceLadder } from '../symmetryModel';
import { fillingNotes, fillingHelp, LADDER_EDGE_DECIMALS, positionsNote } from '../siteFillingText';
import { brickCif } from '../symmetryCif';
import { downloadBlob } from '../figureExport';
import { moveRatios } from '../moveStats';
import { SymTolContext } from '../symTolContext';
import { Card, CardNote, Chip, Pill, Stat, StatRail, UnitField, useIssue, useReportIssue, useResolveIssue } from '../ui';
import InfoBadge from '../ui/InfoBadge';
import useLabelIssues from '../useLabelIssues';
import './ModelSummary.css';

const vectorLength = (vector) => Math.sqrt(vector.reduce((sum, value) => sum + value * value, 0));

const angleBetween = (a, b) => {
    const denominator = Math.max(vectorLength(a) * vectorLength(b), 1e-12);
    const cosine = a.reduce((sum, value, index) => sum + value * b[index], 0) / denominator;
    const clamped = Math.max(-1, Math.min(1, cosine));
    return Math.acos(clamped) * (180 / Math.PI);
};

const formatNumber = (value, digits = 3) => Number(value).toLocaleString(undefined, {
    maximumFractionDigits: digits
});

// Ladder brick style: more operations → deeper accent fill (theme-aware via
// color-mix over the panel), with a legible label colour for the fill darkness:
// dark text up to a 49% fill, then white on a deep one (86–98% of the strong
// accent). Between the two neither ink reaches 4.5 : 1.
const brickStyle = (nSpace, maxOps) => {
    const level = maxOps > 1 ? Math.log(nSpace) / Math.log(maxOps) : 0;
    const deep = level > 0.5;
    const pct = Math.round(deep ? 74 + level * 24 : 12 + level * 74);
    return {
        background: `color-mix(in srgb, var(${deep ? '--accent-strong' : '--accent'}) ${pct}%, var(--panel-raised))`,
        color: deep ? 'var(--on-accent)' : 'var(--text)'
    };
};

// A number field of the card: taken on Enter or on leaving the field; what is out of `range`, or
// not a whole number where `whole` is set, is not taken.
const CardNumber = ({ value, onChange, range, whole = false, unit, label, title }) => {
    const [draft, setDraft] = useState(null);
    const [min, max] = range;
    const valid = draft === null || (Number(draft) >= min && Number(draft) <= max && (!whole || Number.isInteger(Number(draft))));
    const commit = () => {
        if (draft !== null && valid) onChange(Math.round(draft * 100) / 100);
        setDraft(null);
    };
    return (
        <UnitField
            unit={unit}
            invalid={!valid}
            title={title}
            inputProps={{
                type: 'number', min, max, step: whole ? 1 : 0.05, 'aria-label': label, 'aria-invalid': !valid,
                value: draft ?? value,
                onChange: (event) => setDraft(event.target.value),
                onBlur: commit,
                onKeyDown: (event) => { if (event.key === 'Enter') commit(); }
            }}
        />
    );
};

// What the atom-line parser could not use (both runtimes report the same
// counts: browserData.structureFromRmc6f / Flask /api/structure `parseReport`),
// condensed for the card; the full sentence goes in its ? help (and the
// value's tooltip). Null when the atom section parsed cleanly.
const parseSummary = ({ parseReport: report, parseWarning: warning }) => {
    if (!report || !warning) return null;
    const skipped = (report.invalidLines || 0) + (report.nonFiniteLines || 0);
    const accepted = (report.parsedAtoms || 0) + (report.coordsOnlyAtoms || 0);
    const missing = Number.isFinite(report.declaredAtoms) ? report.declaredAtoms - accepted : null;
    return { warning, skipped, missing, declared: report.declaredAtoms };
};

// `showSymmetry={false}` renders the model card alone — pages that want the
// structure facts without the Detected SG card (Bond Geometry) opt out, and
// the symmetry finder is skipped entirely rather than computed and hidden.
// `stale` (Dashboard Live Data): a re-read came back shorter than the header
// declares, so the card still shows the previous complete read — flagged by a
// chip in the heading.
const ModelSummary = ({ structure, showSymmetry = true, stale = false }) => {
    // Tolerance is shared via context (kept across page switches); fall back to
    // local state if no provider is present.
    // Atoms the parser skipped are listed in the page's Problems section too.
    useIssue('structure-atoms-skipped', structure?.parseWarning, { severity: 'warning', source: 'Atoms skipped' });
    const [open, setOpen] = useState(false);
    const sharedSymTol = useContext(SymTolContext);
    const localSymTol = useState(0.2);
    const localTolMax = useState(LADDER_TOL_MAX);
    const [pick, setSymTol, tolMax, setTolMax, foldCells = NO_FOLD, setFoldCells] = sharedSymTol ?? [...localSymTol, ...localTolMax];
    // A pick above the limit reads the ladder's last brick, and holds again when the limit is raised.
    const symTol = Math.min(pick, tolMax);
    // The headline, comparisons and CIF all start from the same cell.
    const folded = useMemo(() => (showSymmetry ? foldStructure(structure, foldCells) : structure), [structure, foldCells, showSymmetry]);
    const foldedCell = folded?.fold && (folded.fold.refused ?? `cell ${conventionalCell(folded).map((row) => formatNumber(vectorLength(row))).join(' × ')} Å`);

    // Symmetry finder (FINDSYM-like): space group + Wyckoff orbits at `symTol`,
    // plus the full symmetry-vs-tolerance ladder. Runs client-side, no backend.
    const symmetry = useMemo(
        () => (showSymmetry ? describeSymmetry(folded, symTol, tolMax) : null),
        [folded, symTol, tolMax, showSymmetry]
    );
    // Only where the card shows a group: its average sites come from the labels.
    useLabelIssues('structure-labels', symmetry && !symmetry.skipped ? structure : null);
    const ladder = useMemo(
        () => (showSymmetry ? toleranceLadder(folded, tolMax) : []),
        [folded, tolMax, showSymmetry]
    );
    const maxOps = ladder.length ? Math.max(...ladder.map((b) => b.nSpace)) : 1;

    // Brick widths are NOT the raw tolerance range — the full-symmetry rung holds
    // over most of the axis and would dominate. Cap the widest rung at ~1/3 and
    // split the rest evenly, so the progression reads clearly.
    const widestBrick = ladder.reduce((best, b, i) => ((b.to - b.from) > (ladder[best].to - ladder[best].from) ? i : best), 0);
    const brickWidth = (i) => (ladder.length <= 1 ? 100 : i === widestBrick ? 34 : 66 / (ladder.length - 1));

    const brickAt = (ladder, tol) => ladder.findLast(b => b.from <= tol + 1e-9) ?? null;
    const selectedBrick = brickAt(ladder, symTol);
    const comparisons = useMemo(() => {
        const kinds = open && selectedBrick ? sharedKinds(folded) : [];
        if (!kinds.length) return null;
        if (!folded.atoms && folded.points?.length !== folded.totalAtoms) {
            return <CardNote>Comparing shared sites needs every atom. Only {folded.points?.length ?? 0} of {folded.totalAtoms} were read.</CardNote>;
        }
        const line = (label, group, brick) => (
            <div className="ui-stat__sub" key={label}>
                <b>{label}</b> · {group.spaceGroup}{brick && ` · from ${brick.from.toFixed(2)} Å`}
                {group.positionOnlyGroup && ` · ${positionsNote(group.positionOnlyGroup)}`}
                {group.skipped && ` · ${group.reason}`}
            </div>
        );
        return (
            <>
                {line('All together', symmetry, selectedBrick)}
                {kinds.map(kind => {
                    const model = onlyKind(folded, kind);
                    const brick = brickAt(toleranceLadder(model, tolMax), symTol);
                    const label = kind === 'Va' ? 'Only vacancies' : `Only ${kind}`;
                    return line(label, describeSymmetry(model, symTol, tolMax), brick);
                })}
            </>
        );
    }, [open, folded, selectedBrick, symmetry, symTol, tolMax]);

    // The selected group (the brick holding symTol, i.e. the headline) can be downloaded as
    // its symmetry-averaged CIF (symmetryCif.js) from the button under the card's title. A
    // failed export is listed in the page's Problems section until an export succeeds, as
    // SaveMenu does for figures.
    const reportIssue = useReportIssue();
    const resolveIssue = useResolveIssue();
    const downloadCif = (brick) => {
        try {
            const { filename, text } = brickCif(folded, brick, { tolMax });
            downloadBlob(new Blob([text], { type: 'chemical/x-cif' }), filename);
            if (resolveIssue) resolveIssue('symmetry-cif');
        } catch (err) {
            if (reportIssue) reportIssue({ source: `CIF · ${brick.spaceGroup}`, message: err?.message || String(err), key: 'symmetry-cif' });
            else console.error('CIF export failed:', err);
        }
    };

    const summary = useMemo(() => {
        if (!structure?.latticeVectors || !structure?.supercell) return null;

        const [a, b, c] = structure.latticeVectors;
        const angles = [angleBetween(b, c), angleBetween(a, c), angleBetween(a, b)];
        const elementEntries = Object.entries(structure.elementCounts || {})
            .sort(([a], [b]) => a.localeCompare(b));
        const referenceSites = Object.values(structure.atomIndices || {}).reduce((sum, indices) => sum + indices.length, 0);

        return {
            source: structure.source?.split('/').pop() || 'Structure file',
            referenceSites,
            cellLengths: conventionalCell(structure).map(vectorLength),
            angles,
            elementEntries,
            moves: moveRatios(structure.moves, structure.totalAtoms),
            parse: parseSummary(structure)
        };
    }, [structure]);

    if (!summary) return null;

    const siteCount = count => count > 0 && (
        <span className="ui-stat__sub">{formatNumber(count, 0)} sites</span>
    );
    const moves = summary.moves || {};
    const counters = [
        { label: 'Generated', value: moves.generatedPerAtom, count: moves.generated, digits: 1 },
        { label: 'Accepted', value: moves.acceptedPerAtom, count: moves.accepted, digits: 2 }
    ].filter(counter => counter.value !== undefined);

    return (
        <div className="ui-stack">
            <StatRail
                aria-label="Model information"
                data-copilot-card="model-info"
                headingProps={{ title: structure.source || summary.source }}
                heading={(
                    <>
                        Model information
                        <span className="ui-stat-rail__source">{summary.source}</span>
                        {stale && (
                            <Chip
                                tone="warn"
                                title="The .rmc6f could not be read to its end (still being written?); showing the previous complete read."
                            >
                                previous read
                            </Chip>
                        )}
                    </>
                )}
            >
                {/* Three bands — the cell, the atom counts, the move counters —
                    each start a row when the stats do not fit on one line (and
                    on a phone, where the cell lengths take a full row). */}
                <Stat label="Cell (Å)" className="model-stat-wide">
                    {summary.cellLengths.map((value) => formatNumber(value)).join(' × ')}
                </Stat>
                {/* The lattice angles of the cell, not a per-atom value: the
                    label says so (the Bond Geometry page shows this card above
                    its own angle-count tile). */}
                <Stat
                    label="Cell angles"
                    ddProps={{ title: 'α · β · γ: the angles between b and c, a and c, a and b' }}
                >
                    {summary.angles.map((value) => `${formatNumber(value, 1)}°`).join(' · ')}
                </Stat>
                <Stat label="Supercell">
                    {structure.supercell.map((value) => formatNumber(value, 0)).join(' × ')}
                </Stat>
                {summary.elementEntries.map(([element, count], index) => (
                    <Stat key={element} symbol label={element} band={index === 0}>
                        {formatNumber(count, 0)}
                        {siteCount(structure.atomIndices?.[element]?.length)}
                    </Stat>
                ))}
                <Stat label="Total atoms" band={!summary.elementEntries.length}>
                    {formatNumber(structure.totalAtoms, 0)}
                    {siteCount(summary.referenceSites)}
                </Stat>
                {/* Atom lines the parser could not use: unparsed layouts, non-finite
                    coordinates, or fewer atoms than the header declares (e.g. a
                    Live Data read of a file still being written). */}
                {summary.parse && (
                    <Stat
                        role="status"
                        label={(
                            <>
                                Parse warning{' '}
                                <InfoBadge label="Parse warning details">{summary.parse.warning}</InfoBadge>
                            </>
                        )}
                        ddProps={{ title: summary.parse.warning }}
                    >
                        {summary.parse.skipped > 0
                            ? `${formatNumber(summary.parse.skipped, 0)} lines skipped`
                            : `${formatNumber(Math.abs(summary.parse.missing ?? 0), 0)} atoms ${summary.parse.missing > 0 ? 'missing' : 'extra'}`}
                        {summary.parse.declared != null && (
                            <span className="ui-stat__sub">
                                header declares {formatNumber(summary.parse.declared, 0)}
                            </span>
                        )}
                    </Stat>
                )}
                {counters.map(({ label, value, count, digits }, i) => (
                    <Stat
                        key={label}
                        end
                        band={i === 0}
                        label={`${label} / atom`}
                        ddProps={{ title: `${formatNumber(count, 0)} moves ${label.toLowerCase()} over ${formatNumber(structure.totalAtoms, 0)} atoms` }}
                    >
                        {formatNumber(value, digits)}
                        <span className="ui-stat__sub">{formatNumber(count, 0)} moves</span>
                    </Stat>
                ))}
                {moves.acceptedPerGenerated !== undefined && (
                    <Stat end label="Accepted / generated" ddProps={{ title: 'Acceptance ratio: accepted moves as a fraction of those generated' }}>
                        {formatNumber(moves.acceptedPerGenerated, 3)}
                        <span className="ui-stat__sub">{formatNumber(moves.acceptedPerGenerated * 100, 1)}% accepted</span>
                    </Stat>
                )}
            </StatRail>

            {symmetry && (
                <Card as="section" className="ui-stat-rail sym-card" aria-label="Detected space group" data-copilot-card="detected-sg">
                    <h2 className="ui-stat-rail__title">
                        Detected SG
                        <InfoBadge label="How space-group detection works">
                            <p>
                                The average (reference) site positions from the <code>.rmc6f</code> model
                                are tested for the symmetry operations {'{R | t}'} that map them onto
                                themselves within a position tolerance (Å). Each matching operation is
                                split into a rotation and a translation part, so screw axes and glide
                                planes are named as such, giving the Hermann–Mauguin symbol and number.{' '}{fillingHelp}
                            </p>
                            <p>
                                It runs entirely in your browser — no fitting or external service.
                                Loosening the tolerance can reveal higher symmetry. The ladder shows which
                                space group holds over each tolerance range, up to the
                                maximum tolerance you set. Towards the distance between neighbouring
                                atoms, different sites can be taken for one another.
                            </p>
                            <p>
                                The unit cell is the <code>.rmc6f</code> supercell divided by its supercell
                                dimensions, but the symbol is reported in its standard setting: the finder also
                                tries the other axis orders and cells built from the symmetry elements (a centred
                                or primitive cell, or the true cell of a supercell). Where no standard setting is
                                found the crystal class is shown, without a number; a symbol marked ≥ is a lower
                                bound. Unlike FINDSYM the card does not shift the origin (the CIF below does).
                            </p>
                            <p>
                                For a run set up with a supercell as its unit cell (2 × 2 × 2, say), set <em>Cell
                                repeats</em> to how often the true cell repeats along a, b and c. Every atom is
                                then laid on the nearest place of its element in that smaller cell, however far, and
                                the card and its CIF describe it; a real pattern between the parts turns into thermal
                                motion, or into a mixed or partly empty site.
                            </p>
                            <p>
                                The CIF button under the title downloads the selected group&apos;s structure. It is
                                averaged, not idealized: each site&apos;s mean over its copies in the box is averaged
                                over its orbit, so special positions are exact and free coordinates keep their
                                measured values. U<sub>ij</sub> is the spread of every atom of the orbit about that
                                position, so a distortion the group averages away shows up there. Orbits are taken at
                                the brick&apos;s tightest tolerance. The cell is the standard one the symbol is named in,
                                on International Tables&apos; origin (of the equivalent ones, the one nearest the
                                <code>.rmc6f</code> origin), so every site gets its Wyckoff letter; a group with no
                                standard cell is written in the <code>.rmc6f</code> cell with its operations listed.
                            </p>
                            <p>
                                Options compares all atoms together with one kind at a time on the sites it shares.
                                Vacancies need <code>Va</code> rows in the file. A position based on only a few atoms
                                is uncertain.
                            </p>
                            {symmetry.skipped && <p>{symmetry.reason}</p>}
                        </InfoBadge>
                        {selectedBrick && (
                            <span className="ui-save sym-cif-action">
                                <button
                                    type="button"
                                    className="ui-save__trigger"
                                    title={`Download the symmetry-averaged structure in ${selectedBrick.spaceGroup}${selectedBrick.spaceGroupNumber ? ` (No. ${selectedBrick.spaceGroupNumber})` : ''} as a CIF`}
                                    aria-label={`Download CIF for ${selectedBrick.spaceGroup}`}
                                    onClick={() => downloadCif(selectedBrick)}
                                >
                                    <span className="ui-save__icon" aria-hidden="true">⤓</span>
                                    <span className="sym-cif-label">CIF · {selectedBrick.spaceGroup}</span>
                                </button>
                            </span>
                        )}
                    </h2>
                    <dl className="ui-stat-rail__stats">
                        {/* A skipped (not analysed) structure has no fit -- maxResidual is
                            NaN -- so its tooltip gives the reason, never 'fits to NaN Å'. */}
                        <Stat
                            label="Space group"
                            ddProps={{
                                title: symmetry.skipped
                                    ? symmetry.reason
                                    : `Point group ${symmetry.pointGroup}${Number.isFinite(symmetry.maxResidual)
                                        ? ` · ${symmetry.primitive ? 'pooled sites fit' : 'fits'} to ${symmetry.maxResidual.toFixed(3)} Å`
                                        : ''}`
                            }}
                        >
                            {symmetry.spaceGroup}
                            <span className="ui-stat__sub">
                                {symmetry.spaceGroupNumber ? `No. ${symmetry.spaceGroupNumber} · ` : ''}{symmetry.pointGroup}
                            </span>
                        </Stat>
                        <Stat label="Operations">
                            {symmetry.nSpace}
                            <span className="ui-stat__sub">{symmetry.primitive ? 'per standard cell' : 'symmetry ops'}</span>
                        </Stat>
                        {(ladder.length > 0 || foldedCell) && (
                            <Stat
                                className="sym-ladder-cell"
                                dtProps={{ className: 'sym-ladder-dt' }}
                                label={ladder.length > 0 && (
                                    <>
                                        <span>Space group vs. tolerance</span>
                                        <span className="sym-tol-arrow" title="Bricks run from tight (left) to loose (right) atomic-position tolerance">atom pos. tol. →</span>
                                    </>
                                )}
                            >
                                {ladder.length > 0 && <div className="sym-ladder" role="group" aria-label="Space group vs. tolerance — click to select">
                                    {ladder.map((b, i) => {
                                        const active = b === selectedBrick;
                                        const digits = b.pooledFit || b.to - b.from < 0.01 ? LADDER_EDGE_DECIMALS : 2;
                                        const fit = b.pooledFit ? ` · separate pooled fit ${b.pooledFit}` : '';
                                        const midpoint = (b.from + b.to) / 2;
                                        return (
                                            <button
                                                key={i}
                                                type="button"
                                                className={`sym-brick${active ? ' is-active' : ''}`}
                                                aria-pressed={active}
                                                aria-label={fit ? b.spaceGroup + fit : undefined}
                                                style={{ '--brick-w': brickWidth(i), ...brickStyle(b.nSpace, maxOps) }}
                                                title={`${b.spaceGroup}${b.spaceGroupNumber ? ` (No. ${b.spaceGroupNumber})` : ''} · holds ${b.from.toFixed(digits)}–${b.to.toFixed(digits)} Å · ${b.nSpace} ops${b.primitive ? ' per standard cell' : ''}${fit} — click to select`}
                                                onClick={() => setSymTol(midpoint + 1e-9 < b.to ? midpoint : b.from)}
                                            >
                                                <span className="sym-brick-label">{b.spaceGroup}</span>
                                            </button>
                                        );
                                    })}
                                </div>}
                                {[foldedCell,
                                    ladder.some(b => b.primitive) && 'Where translations join sites, operations are counted in the standard cell. Shading can change with the cell.',
                                    ...fillingNotes(symmetry), ...foldNotes(folded.fold)]
                                    .filter(Boolean).map(note => <CardNote key={note}>{note}</CardNote>)}
                            </Stat>
                        )}
                    </dl>
                    <Pill className="sym-toggle" aria-expanded={open} onClick={() => setOpen(!open)}>
                        Options
                        {!open && isFolded(foldCells) && ` · cell ${foldCells.join(' × ')}`}
                        {!open && tolMax !== LADDER_TOL_MAX && ` · max. ${tolMax} Å`}
                        <span aria-hidden="true">{open ? ' ▴' : ' ▾'}</span>
                    </Pill>
                    {open && (
                        <dl className="ui-stat-rail__stats sym-options">
                            {/* Also without a ladder: a tighter limit can bring a cell within the operation budget. */}
                            <Stat label="Max. tolerance">
                                <CardNumber
                                    value={tolMax}
                                    onChange={setTolMax}
                                    range={LADDER_TOL_RANGE}
                                    unit="Å"
                                    label="Maximum tolerance"
                                    title={`Loosest atomic-position tolerance of the ladder, ${LADDER_TOL_RANGE.join('–')} Å`}
                                />
                            </Stat>
                            {/* The repeats live in App's shared state: a card outside it has none to set. */}
                            {setFoldCells && (
                                <Stat label="Cell repeats">
                                    <span className="ui-pair sym-repeats">
                                        {['a', 'b', 'c'].map((axis, i) => (
                                            <CardNumber
                                                key={axis}
                                                value={foldCells[i]}
                                                onChange={(next) => setFoldCells(foldCells.map((n, k) => (k === i ? next : n)))}
                                                range={FOLD_RANGE}
                                                whole
                                                unit={axis}
                                                label={`Cell repeats along ${axis}`}
                                                title={`How often the true cell repeats along ${axis} in the .rmc6f unit cell, ${FOLD_RANGE.join('–')}`}
                                            />
                                        ))}
                                    </span>
                                </Stat>
                            )}
                            {comparisons && <Stat className="sym-ladder-cell" label="Shared sites, one kind at a time">{comparisons}</Stat>}
                        </dl>
                    )}
                </Card>
            )}
        </div>
    );
};

export default ModelSummary;
