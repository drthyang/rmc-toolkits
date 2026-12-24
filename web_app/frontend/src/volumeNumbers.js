// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// How Volume Fit writes its numbers (pure).

/** An index h, k or l in r.l.u.: four decimals at most, and no "-0". */
export const formatIndex = (value) => String(Number(value.toFixed(4)) + 0);

/** A value of data, fit or difference, five digits; one too large for exp() says so. */
export const formatValue = (value) => {
    if (value === Infinity) return 'too large to show';
    if (!Number.isFinite(value)) return '—';
    if (value === 0) return '0';
    const size = Math.abs(value);
    return size >= 1e-3 && size < 1e6 ? String(Number(value.toPrecision(5))) : value.toExponential(3);
};
