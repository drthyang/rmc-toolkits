// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit: which volumes a run has and where their files are
// (volumeFiles.js, volumeRun.js), in a folder picked in the browser and in one
// the local server lists.

import { afterEach, describe, expect, it, vi } from 'vitest';

import { makeRunFromEntries } from '../browserData.js';
import { controlVolumes } from '../volumeFiles.js';
import { pickedRunVolumes, serverRunVolumes } from '../volumeRun.js';

afterEach(() => vi.unstubAllGlobals());

const HEAD = 'DIFFUSE_SCATTERING3D ::';
const RMC6F = 'header\nAtoms:\n1 Ga [1] 0.25 0.25 0.25 1 0 0 0\n';

describe('controlVolumes: the file RMCProfile 6.9.0-rc.0 opened for each control file', () => {
    it.each([
        ['  > FILENAME :: d/v.h5', 'd/v.h5'], ['>FILENAME::d/v.h5', 'd/v.h5'], ['  > filename :: d/v.h5', 'd/v.h5'],
        ['  > FILENAME :: d/v.h5   %% comment', 'd/v.h5'], ['  > FILENAME :: ./d/v.h5', './d/v.h5'],
        ['  > FILENAME :: ../up/v.h5', '../up/v.h5'], ['  > FILENAME :: d/my v.h5', 'd/my v.h5'],
        ['  > FILENAME ::\td/v.h5\t', 'd/v.h5'], ['%% > FILENAME :: d/w.h5\n  > FILENAME :: d/v.h5', 'd/v.h5'],
        ['\n  > FILENAME :: d/v.h5', 'd/v.h5'], ['%% a comment\n  > FILENAME :: d/v.h5', 'd/v.h5'],
        ['  > WEIGHT :: 1\n  > FILENAME :: d/v.HDF5', 'd/v.HDF5'], ['  > FILENAME :: d/v.h5\r', 'd/v.h5']
    ])('%j', (lines, name) => {
        expect(controlVolumes(`TITLE :: box\n${HEAD}\n${lines}\n\nEND ::`)).toEqual([name]);
        expect(controlVolumes(`TITLE :: box\r\n  ${HEAD.toLowerCase()}\r\n${lines}\r\nEND ::`)).toEqual([name]);
    });

    it('takes every block, no other data, and nothing after the end', () => {
        expect(controlVolumes([
            'NEUTRON_RECIPROCAL_SPACE_DATA :: 1', '  > FILENAME :: a.sq', HEAD, '  > FILENAME :: one.h5', HEAD, '  > FILENAME :: two.nx',
            'BRAGG ::', '  > FILENAME :: b.h5', 'END ::', HEAD, '  > FILENAME :: three.h5'
        ].join('\n'))).toEqual(['one.h5', 'two.nx']);
        expect(controlVolumes(undefined)).toEqual([]);
    });
});

/** A run as a picked folder gives it; `texts` maps paths to contents. */
const pick = (texts) => makeRunFromEntries(Object.entries(texts).map(([path, text]) => (
    { path: `run/${path}`, file: new File([text], path.split('/').pop()) }
)));
const opened = async (volume) => {
    const { data, calc } = await volume.open();
    return [await data.text(), await calc.text()];
};

describe('a picked folder', () => {
    const control = (...names) => names.map((name) => `${HEAD}\n  > FILENAME :: ${name}`).join('\n');

    it('finds the pair the control file names in a subfolder, and hands the control file on', async () => {
        const run = await pick({
            'a.rmc6f': RMC6F, 'a.dat': `\ufeffLOGARITHMIC ::\n${control('./inputs/v.h5')}`, 'a_FQ1.csv': '',
            'inputs/v.h5': 'measured', 'inputs/v_calc.h5': 'fitted', 'v.h5': 'another', 'v_calc.h5': 'another'
        });
        const { volumes, textOnly } = await pickedRunVolumes(run);
        expect([volumes.map(({ name }) => name), textOnly]).toEqual([['./inputs/v.h5'], []]);
        expect(await opened(volumes[0])).toEqual(['measured', 'fitted']);
        expect(volumes[0].control.charCodeAt(0)).toBe(0xfeff);
    });

    it('finds a file named with the \\ of Windows', async () => {
        const run = await pick({ 'deep/a.rmc6f': RMC6F, 'deep/a.dat': control('..\\data\\v.h5'), 'data/v.h5': 'measured', 'data/v_calc.h5': 'fitted' });
        const { volumes } = await pickedRunVolumes(run);
        expect(volumes.map(({ name }) => name)).toEqual(['../data/v.h5']);
        expect(await opened(volumes[0])).toEqual(['measured', 'fitted']);
    });

    it('takes the folder of the model, not the top one, as the place to start from', async () => {
        const run = await pick({
            'deep/a.rmc6f': RMC6F, 'deep/a.dat': control('../data/v.h5'), 'data/v.h5': 'measured', 'data/v_calc.h5': 'fitted',
            'x.h5': '', 'x_calc.h5': ''
        });
        const { volumes } = await pickedRunVolumes(run);
        expect(await opened(volumes[0])).toEqual(['measured', 'fitted']);
    });

    it('lists the volumes of several blocks in the order of the control file', async () => {
        const run = await pick({ 'a.rmc6f': RMC6F, 'a.dat': control('z.h5', 'b.nx', 't.dat', 'z.h5') });
        const { volumes, textOnly } = await pickedRunVolumes(run);
        expect([volumes.map(({ name }) => name), textOnly]).toEqual([['z.h5', 'b.nx'], ['t.dat']]);
    });

    it('without a control file takes the pairs beside the model, and does not know whether they are logarithms', async () => {
        const run = await pick({
            'a.rmc6f': RMC6F, 'other.dat': 'LOGARITHMIC ::', 'v.h5': 'measured', 'v_calc.h5': 'fitted', 'sub/w.h5': '', 'sub/w_calc.h5': ''
        });
        const { volumes } = await pickedRunVolumes(run);
        expect(volumes.map(({ name, control: text }) => [name, text])).toEqual([['v.h5', undefined]]);
    });

    it('does not lend a control file that names no volume to a pair lying beside it', async () => {
        const run = await pick({ 'a.rmc6f': RMC6F, 'a.dat': 'LOGARITHMIC ::', 'v.h5': '', 'v_calc.h5': '' });
        expect((await pickedRunVolumes(run)).volumes[0].control).toBeUndefined();
    });

    it('finds a file whose name differs in capitals alone, as the disk did for RMCProfile', async () => {
        const run = await pick({ 'a.rmc6f': RMC6F, 'a.dat': control('Inputs/V.h5'), 'inputs/v.h5': 'measured', 'inputs/V_calc.h5': 'fitted' });
        expect(await opened((await pickedRunVolumes(run)).volumes[0])).toEqual(['measured', 'fitted']);
    });

    it('says which file is missing and where it looked', async () => {
        const run = await pick({ 'a.rmc6f': RMC6F, 'a.dat': control('inputs/v.h5', '/data/w.h5', '../../up/x.h5'), 'inputs/v.h5': 'measured', 'v_calc.h5': '' });
        const { volumes } = await pickedRunVolumes(run);
        await expect(volumes[0].open()).rejects.toMatchObject({ code: 'missing', message: expect.stringMatching(/^inputs\/v_calc\.h5 was not found \(looked in “run”/) });
        await expect(volumes[1].open()).rejects.toMatchObject({ code: 'missing', message: expect.stringContaining('/data/w.h5') });
        await expect(volumes[2].open()).rejects.toMatchObject({ code: 'missing' });
    });

    it('opens the files as they are then, not as they were when the run was opened', async () => {
        const run = await pick({ 'a.rmc6f': RMC6F, 'a.dat': control('v.h5'), 'v.h5': 'measured' });
        const later = await pick({ 'a.rmc6f': RMC6F, 'a.dat': control('v.h5'), 'v.h5': 'measured', 'v_calc.h5': 'the first save' });
        const { volumes } = await pickedRunVolumes(run, () => later);
        expect(await opened(volumes[0])).toEqual(['measured', 'the first save']);
    });

    it('has none in a run without any, and says why a huge control file was not read', async () => {
        expect(await pickedRunVolumes(await pick({ 'a.rmc6f': RMC6F, 'a.dat': 'TITLE :: x' }))).toEqual({ volumes: [], textOnly: [], note: null });
        const run = await pick({ 'a.rmc6f': RMC6F, 'a.dat': `${control('v.h5')}\n${' '.repeat(1000001)}` });
        expect(await pickedRunVolumes(run)).toMatchObject({ volumes: [], note: expect.stringContaining('1 MB') });
    });
});

describe('a folder on the server', () => {
    const json = (body, status = 200) => new Response(JSON.stringify(body), { status });
    const listing = { control: { name: 'a.dat', text: `LOGARITHMIC ::\n${HEAD}\n > FILENAME :: in/v &.h5`, problem: null }, files: ['x.h5', 'x_calc.h5'] };
    const serve = (answer) => {
        const fetch = vi.fn(async (url, options) => {
            const query = Object.fromEntries(new URL(url, 'http://localhost').searchParams);
            return query.data ? answer(query, options) : json(listing);
        });
        vi.stubGlobal('fetch', fetch);
        return fetch;
    };

    it('asks once for the names, and for the two files only when the volume is opened', async () => {
        const fetch = serve(({ part }) => new Response(part));
        const { volumes } = await serverRunVolumes('/runs/a b');
        expect(fetch).toHaveBeenCalledOnce();
        expect(volumes.map(({ name }) => name)).toEqual(['in/v &.h5']);
        expect(volumes[0].control).toBe(listing.control.text);
        expect(await opened(volumes[0])).toEqual(['data', 'calc']);
        const asked = fetch.mock.calls.slice(1).map(([url]) => Object.fromEntries(new URL(url, 'http://localhost').searchParams));
        expect(asked).toEqual(['data', 'calc'].map((part) => ({ dir: '/runs/a b', data: 'in/v &.h5', part })));
    });

    it('passes on what is missing, what was refused, and a download that broke off', async () => {
        const open = async (answer) => {
            serve(answer);
            return (await serverRunVolumes('run')).volumes[0].open();
        };
        await expect(open(() => json({ error: 'in/v_calc.h5 was not found.' }, 404)))
            .rejects.toMatchObject({ code: 'missing', message: expect.stringMatching(/^in\/v_calc\.h5 was not found \(looked in the folder run\)/) });
        await expect(open(() => json({ error: 'Folder not found.' }, 404)))
            .rejects.toMatchObject({ code: 'unreadable', message: 'The folder run was not found: it may have been moved or renamed.' });
        await expect(open(() => json({ error: 'v.h5 is outside the data folders of this server.' }, 403)))
            .rejects.toMatchObject({ code: 'unreadable', message: 'v.h5 is outside the data folders of this server.' });
        await expect(open(() => new Response('<html>', { status: 502 }))).rejects.toMatchObject({ code: 'unreadable', message: expect.stringContaining('502') });
        const broken = { ok: true, blob: async () => { throw new TypeError('network error'); } };
        await expect(open(() => broken)).rejects.toMatchObject({ code: 'unreadable', message: expect.stringContaining('did not arrive whole') });
    });

    it('ends the download when another run is opened', async () => {
        serve((_, { signal }) => new Promise((resolve, reject) => { signal.addEventListener('abort', () => reject(signal.reason)); }));
        const controller = new AbortController();
        const reading = (await serverRunVolumes('run')).volumes[0].open(controller.signal);
        controller.abort();
        await expect(reading).rejects.toMatchObject({ name: 'AbortError' });
    });
});
