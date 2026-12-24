// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit, the pure parts: slices (volumeSlice.js), file matching and the
// logarithm rule (volumeFiles.js), and the page's call (volumeFit.js).

import { describe, expect, it, vi } from 'vitest';

import { VolumeFitError, isLogarithmicRun, pairVolumeFiles, readControlText } from '../volumeFiles.js';
import { readVolumeFit } from '../volumeFit.js';
import { planeAngle, sliceVolume } from '../volumeSlice.js';
import { fixtureBytes, readBytes } from './volumeTestFiles.js';

// Voxel (h, k, l) holds 100 h + 10 k + l + 1 and its fit half of that: the
// number says which voxel it is. (2, 1, 3) is left out.
const SIZE = [5, 3, 4];
const value = (h, k, l) => 100 * h + 10 * k + l + 1;
const invented = () => {
    const [nh, nk, nl] = SIZE;
    const volume = {
        grid: {
            size: SIZE, corner: [-1, 0.5, 2], step: [0.5, 0.25, -0.1], axes: ['h', 'k', 'l'],
            cell: { lengths: [4, 5, 7], angles: [75, 100, 110] }
        },
        data: new Float64Array(60), fitted: new Float64Array(60), leftOut: new Uint8Array(60)
    };
    for (let h = 0; h < nh; h += 1) {
        for (let k = 0; k < nk; k += 1) {
            for (let l = 0; l < nl; l += 1) {
                const i = h + nh * (k + nk * l);
                volume.data[i] = value(h, k, l);
                volume.fitted[i] = value(h, k, l) / 2;
            }
        }
    }
    const out = 2 + nh * (1 + nk * 3);
    volume.data[out] = 0;
    volume.leftOut[out] = 1;
    return volume;
};

describe('sliceVolume', () => {
    const PLANES = {
        HK: { across: 'h', up: 'k', third: 'l', index: 3, at: (x, y) => [x, y, 3], shape: [5, 3] },
        HL: { across: 'h', up: 'l', third: 'k', index: 1, at: (x, y) => [x, 1, y], shape: [5, 4] },
        KL: { across: 'k', up: 'l', third: 'h', index: 2, at: (x, y) => [2, x, y], shape: [3, 4] }
    };

    it.each(Object.entries(PLANES))('%s: every pixel is the stored voxel', (plane, { across, up, third, index, at, shape }) => {
        const slice = sliceVolume(invented(), plane, index);
        expect([slice.x.axis, slice.y.axis, slice.fixed.axis]).toEqual([across, up, third]);
        expect([slice.x.values.length, slice.y.values.length]).toEqual(shape);
        let leftOut = 0;
        for (let y = 0; y < shape[1]; y += 1) {
            for (let x = 0; x < shape[0]; x += 1) {
                const pixel = x + shape[0] * y;
                const known = value(...at(x, y));
                expect(slice.calculated[pixel]).toBe(known / 2);
                if (at(x, y).join() === '2,1,3') {
                    leftOut += 1;
                    expect(slice.leftOut[pixel]).toBe(1);
                    expect(slice.data[pixel]).toBeNaN();
                    expect(slice.difference[pixel]).toBeNaN();
                } else {
                    expect(slice.leftOut[pixel]).toBe(0);
                    expect(slice.data[pixel]).toBe(known);
                    expect(slice.difference[pixel]).toBe(known / 2);
                }
            }
        }
        expect(leftOut).toBe(1);
    });

    it('names the axes in r.l.u., a descending one too', () => {
        const slice = sliceVolume(invented(), 'HL', 2);
        expect(slice.x.values).toEqual([-1, -0.5, 0, 0.5, 1]);
        slice.y.values.forEach((l, i) => expect(l).toBeCloseTo(2 - 0.1 * i, 12));
        expect(slice.fixed).toEqual({ axis: 'k', index: 2, value: 1 });
    });

    it('refuses a plane that is not there', () => {
        [-1, 4, 1.5, undefined].forEach((index) => expect(() => sliceVolume(invented(), 'HK', index)).toThrow(RangeError));
        expect(() => sliceVolume(invented(), 'LH', 0)).toThrow(RangeError);
    });

    it('gives the angle between the reciprocal axes, not the cell angle', () => {
        // Hexagonal: γ = 120°, γ* = 60°.
        expect(planeAngle([90, 90, 120], 'HK')).toBeCloseTo(60, 10);
        expect(planeAngle([90, 90, 120], 'HL')).toBeCloseTo(90, 10);
        // Monoclinic, β = 100°: β* = 80°.
        expect(planeAngle([90, 100, 90], 'HL')).toBeCloseTo(80, 10);
    });

    it('agrees with the angles between the Q vectors RMCProfile stored', async () => {
        const { grid } = await readBytes(fixtureBytes('box.h5'), fixtureBytes('box_calc.h5'));
        // Q(1,0,0) − Q(0,0,0) and so on, from accepted_scattering/q_cartesian (h5py).
        const [h, k, l] = [
            [0.459745266379, 0.123188372848, 0.042891068753],
            [0.000000000000, 0.306831702157, -0.034665483789],
            [0.000000000000, 0.000000000000, 0.411009285837]
        ];
        const between = (a, b) => {
            const dot = (u, v) => u.reduce((sum, x, i) => sum + x * v[i], 0);
            return (Math.acos(dot(a, b) / Math.sqrt(dot(a, a) * dot(b, b))) * 180) / Math.PI;
        };
        expect(planeAngle(grid.cell.angles, 'HK')).toBeCloseTo(between(h, k), 6);
        expect(planeAngle(grid.cell.angles, 'HL')).toBeCloseTo(between(h, l), 6);
        expect(planeAngle(grid.cell.angles, 'KL')).toBeCloseTo(between(k, l), 6);
    });
});

describe('pairVolumeFiles', () => {
    it('pairs a data file with the result beside it, for the three extensions', () => {
        const names = ['a.h5', 'a_calc.h5', 'b.HDF5', 'b_calc.h5', 'c.nx', 'c_calc.h5', 'run/d.h5', 'run/d_calc.h5'];
        expect(pairVolumeFiles(names)).toEqual({
            pairs: [
                { data: 'a.h5', calc: 'a_calc.h5' }, { data: 'b.HDF5', calc: 'b_calc.h5' },
                { data: 'c.nx', calc: 'c_calc.h5' }, { data: 'run/d.h5', calc: 'run/d_calc.h5' }
            ],
            textOnly: []
        });
    });

    it('pairs nothing with a result of another folder, a save being written, or itself', () => {
        expect(pairVolumeFiles([
            'run/a.h5', 'a_calc.h5', 'b.h5', 'b_calc.h5.tmp.29761.3113778924395750.0', 'c_calc.h5', 'start.h5', 'ab.h5'
        ])).toEqual({ pairs: [], textOnly: [] });
    });

    it('names the data whose result is text only', () => {
        expect(pairVolumeFiles(['v.dat', 'v_calc.dat', 'v.log', 'box.dat'])).toEqual({ pairs: [], textOnly: ['v.dat'] });
    });
});

describe('isLogarithmicRun: what RMCProfile 6.9.0-rc.0 did with each control file', () => {
    it.each([
        ['LOGARITHMIC ::', true], ['  LOGARITHMIC ::', true], ['LOGARITHMIC::', true],
        ['logarithmic ::', true], ['LOGARITHMIC :: 1', true],
        ['LINEAR ::', false], ['TITLE :: box', false], ['LOGARITHMIC', false],
        ['%% LOGARITHMIC ::', false], ['! LOGARITHMIC ::', false],
        ['LOGARITHMIC ::\nLINEAR ::', false], ['LINEAR ::\nLOGARITHMIC ::', false],
        // What ends the file, so that the next line is not read; and what does not.
        ...['END ::', 'end ::', '  END ::', '\tEND ::', 'END::', 'END    ::', 'END :: now', 'END :: %% x', 'END :: END ::', 'END\t::']
            .map((end) => [`${end}\nLOGARITHMIC ::`, false]),
        ...['END', 'END :', '  > END ::', '> END', '%% END ::', '! END ::', '# END ::', 'END %% ::', 'THE END ::', 'ENDING ::',
            'END NOW ::', 'COMMENT :: END ::', 'ENDS ::', 'STOP ::'].map((line) => [`${line}\nLOGARITHMIC ::`, true]),
        ['LOGARITHMIC ::\nEND ::\nLINEAR ::', true],
        // The keyword is all that stands before the first `::`; LOG is another name for it.
        ...['LOGARITHMIC    ::', '\tLOGARITHMIC ::', 'LOGARITHMIC\t::', 'LOGARITHMIC :: %% x', 'LOG ::', 'log::', 'LOG :: 5']
            .map((line) => [line, true]),
        ...['LOGARITHMIC %% ::', 'COMMENT :: LOGARITHMIC ::', '> LOGARITHMIC ::', 'NOT LOGARITHMIC ::', 'NO_LOGARITHMIC ::',
            'LOGARITHMICS ::', 'LOGARITHMIC SCALE ::', '# LOGARITHMIC ::', 'LOGARITHMIC : :', 'LOG', 'LOGA ::', 'LOG10 ::',
            'LN ::'].map((line) => [line, false]),
        // Blanks are the space, tab, vertical tab, form feed and carriage return: a no-break space or a byte-order mark makes another word.
        ...['\fLOGARITHMIC ::', 'LOGARITHMIC\f::', '\vLOGARITHMIC ::', 'LOGARITHMIC \v ::', '\rLOGARITHMIC ::', 'LOGARITHMIC\r::',
            '\f\v\r\t LOG\r\f::'].map((line) => [line, true]),
        ...['\fEND ::', 'END\v::', '\rEND\r::'].map((end) => [`${end}\nLOGARITHMIC ::`, false]),
        ['LOGARITHMIC ::\n\fLINEAR\r::', false],
        ...['\u00a0LOGARITHMIC ::', 'LOGARITHMIC\u00a0::', '\ufeffLOGARITHMIC ::'].map((line) => [line, false]),
        ['\u00a0END ::\nLOGARITHMIC ::', true], ['LOGARITHMIC ::\n\ufeffLINEAR ::', true],
        ...['linear ::', 'LINEAR::', 'LINEAR :: 1'].map((line) => [`LOGARITHMIC ::\n${line}`, false]),
        ...['LINEAR', '> LINEAR ::', 'LINEARITY ::', '%% LINEAR ::', '! LINEAR ::', 'COMMENT :: LINEAR ::', 'LINEAR SCALE ::',
            'NOT LINEAR ::', 'LINEAR %% ::', 'LINEAR : :', 'LIN ::'].map((line) => [`LOGARITHMIC ::\n${line}`, true])
    ])('%j: %s', (line, known) => {
        expect(isLogarithmicRun(`TITLE :: box\r\n${line}\r\nEND ::`)).toBe(known);
    });

    it('gets the control file as it stands on the disk: a byte-order mark is part of the first word', async () => {
        const bytes = new TextEncoder().encode('\ufeffLOGARITHMIC ::\nEND ::');
        expect(await new Blob([bytes]).text()).not.toContain('\ufeff'); // what File.text() drops
        const control = await readControlText(new Blob([bytes]));
        expect(control.charCodeAt(0)).toBe(0xfeff);
        expect(isLogarithmicRun(control)).toBe(false);
        expect(isLogarithmicRun(await readControlText(new Blob(['LOGARITHMIC ::'])))).toBe(true);
    });

    it('is not known without the control file', () => {
        expect(isLogarithmicRun(undefined)).toBeNull();
    });
});

describe('readVolumeFit', () => {
    const fakeWorker = (answer) => {
        const worker = { terminate: vi.fn(), postMessage: vi.fn(() => queueMicrotask(() => answer?.(worker))) };
        return worker;
    };
    const files = { data: new Blob(['a']), calc: new Blob(['b']) };

    it('adds whether the values are logarithms, and ends its worker', async () => {
        const answer = (worker) => worker.onmessage({ data: { result: { rw: 0.2 } } });
        const worker = fakeWorker(answer);
        expect(await readVolumeFit({ ...files, control: 'LOGARITHMIC ::' }, () => worker)).toEqual({ rw: 0.2, logarithmic: true });
        expect(worker.postMessage).toHaveBeenCalledWith(files);
        expect(worker.terminate).toHaveBeenCalledOnce();
        expect(await readVolumeFit(files, () => fakeWorker(answer))).toEqual({ rw: 0.2, logarithmic: null });
    });

    it('rejects with the refusal, a worker that cannot start, or the abort', async () => {
        const refused = fakeWorker((worker) => worker.onmessage({ data: { error: { code: 'no-fit', message: 'words' } } }));
        await expect(readVolumeFit(files, () => refused)).rejects.toEqual(new VolumeFitError('no-fit', 'words'));
        expect(refused.terminate).toHaveBeenCalledOnce();
        const broken = fakeWorker((worker) => worker.onerror());
        await expect(readVolumeFit(files, () => broken)).rejects.toMatchObject({ code: 'unreadable' });
        expect(broken.terminate).toHaveBeenCalledOnce();
        const controller = new AbortController();
        const silent = fakeWorker();
        const read = readVolumeFit({ ...files, signal: controller.signal }, () => silent);
        controller.abort();
        await expect(read).rejects.toMatchObject({ name: 'AbortError' });
        expect(silent.terminate).toHaveBeenCalledOnce();
    });

    it('starts no worker when it was aborted before', async () => {
        const start = vi.fn(() => fakeWorker());
        await expect(readVolumeFit({ ...files, signal: AbortSignal.abort() }, start)).rejects.toMatchObject({ name: 'AbortError' });
        expect(start).not.toHaveBeenCalled();
    });

    it('ends the worker when the files cannot be handed to it', async () => {
        const worker = fakeWorker();
        worker.postMessage = () => { throw new DOMException('not cloneable', 'DataCloneError'); };
        await expect(readVolumeFit(files, () => worker)).rejects.toMatchObject({ code: 'unreadable' });
        expect(worker.terminate).toHaveBeenCalledOnce();
    });
});
