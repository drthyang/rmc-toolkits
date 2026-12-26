// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

const LOG_SQRT_2PI = 0.5 * Math.log(2 * Math.PI);

// Stirling-series remainder lnGamma(x) - [(x - 0.5) ln x - x + ln sqrt(2 pi)],
// accurate to ~1e-16 for x >= 15.
const stirlingCorrection = (x) => {
    const r = 1 / x;
    const r2 = r * r;
    return r * (1 / 12 - r2 * (1 / 360 - r2 * (1 / 1260 - r2 * (1 / 1680 - r2 * (1 / 1188 - r2 * (691 / 360360))))));
};

export const logGamma = (x) => {
    if (!(x > 0)) throw new Error('logGamma needs x > 0');
    let shift = 0;
    let z = x;
    while (z < 15) { shift += Math.log(z); z += 1; }
    return (z - 0.5) * Math.log(z) - z + LOG_SQRT_2PI + stirlingCorrection(z) - shift;
};

// log(x^a e^-x / Gamma(a)), the prefactor of both incomplete-gamma branches,
// written for a >= 15 as -a*(u - log1p(u)) + ... (u = x/a - 1) so the large
// cancelling terms never meet in floating point.
const logGammaPrefactor = (a, x) => {
    if (a < 15) return a * Math.log(x) - x - logGamma(a);
    const u = (x - a) / a;
    let uMinusLog1p;
    if (Math.abs(u) < 0.25) {
        // u - log1p(u) = sum_{k>=2} (-1)^k u^k / k
        let term = u * u;
        let sum = 0;
        for (let k = 2; k < 200; k += 1) {
            const piece = term / k;
            sum += k % 2 === 0 ? piece : -piece;
            if (Math.abs(piece) < 1e-17 * Math.abs(sum)) break;
            term *= u;
        }
        uMinusLog1p = sum;
    } else {
        uMinusLog1p = u - Math.log1p(u);
    }
    return -a * uMinusLog1p + 0.5 * Math.log(a) - LOG_SQRT_2PI - stirlingCorrection(a);
};

const GAMMA_EPS = 1e-16;
const GAMMA_MAX_ITER = 100000;

// Regularized incomplete gamma: { lower: P(a, x), upper: Q(a, x) }, each side
// computed directly where it is the small one (series for x < a + 1, Lentz
// continued fraction otherwise) so both tails keep full relative accuracy.
export const regularizedGamma = (a, x) => {
    if (!(a > 0) || !(x >= 0)) throw new Error('regularizedGamma needs a > 0, x >= 0');
    if (x === 0) return { lower: 0, upper: 1 };
    if (x === Infinity) return { lower: 1, upper: 0 };
    const logPrefactor = logGammaPrefactor(a, x);
    if (x < a + 1) {
        let ap = a;
        let term = 1 / a;
        let sum = term;
        for (let n = 0; n < GAMMA_MAX_ITER; n += 1) {
            ap += 1;
            term *= x / ap;
            sum += term;
            if (Math.abs(term) < Math.abs(sum) * GAMMA_EPS) break;
        }
        const lower = sum * Math.exp(logPrefactor);
        return { lower, upper: 1 - lower };
    }
    const tiny = 1e-300;
    let b = x + 1 - a;
    let c = 1 / tiny;
    let d = 1 / b;
    let h = d;
    for (let i = 1; i < GAMMA_MAX_ITER; i += 1) {
        const an = -i * (i - a);
        b += 2;
        d = an * d + b;
        if (Math.abs(d) < tiny) d = tiny;
        c = b + an / c;
        if (Math.abs(c) < tiny) c = tiny;
        d = 1 / d;
        const delta = d * c;
        h *= delta;
        if (Math.abs(delta - 1) < GAMMA_EPS) break;
    }
    const upper = Math.exp(logPrefactor) * h;
    return { lower: 1 - upper, upper };
};
