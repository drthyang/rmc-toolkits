// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The Demo when some of its files cannot be loaded (a network filter that
// refuses one of them, a lost connection): it opens as a picked folder without
// those files does, and says what is missing and what that costs. Only without
// its model is it an error. The same in the app: demoMissingFilesApp.test.jsx.

import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { loadDemoRun, makeRunFromEntries } from '../browserData';

const MODEL = 'GTS_250K.rmc6f';
const OTHERS = [
    'GTS_250K.dat', 'GTS_250K-00.log', 'GTS_250K-01.log', 'GTS_250K-02.log', 'GTS_250K_FQ1.csv',
    'GTS_250K_FQ1partials.csv', 'GTS_250K_FT_XFQ1.csv', 'GTS_250K_PDFpartials.csv', 'GTS_250K_XFQ1.csv'
];
const ALL = [MODEL, ...OTHERS];
const TIME = 1_700_000_000_000;
const BYTES = Object.fromEntries(ALL.map((name) => [name, readFileSync(new URL(`../../public/demo/${name}`, import.meta.url))]));

const status = (code) => async () => ({ ok: false, status: code, blob: async () => new Blob(['Forbidden']) });
const body = (content) => async () => ({ ok: true, status: 200, blob: async () => new Blob([content]) });
const offline = async () => { throw new TypeError('Failed to fetch'); };
const cutOff = async () => ({ ok: true, status: 200, blob: async () => { throw new TypeError('network error'); } });

// The Demo with `answers` ({ [file]: answer }) in place of those files; `asked` collects the addresses.
const loadWith = (answers, asked = []) => {
    vi.spyOn(Date, 'now').mockReturnValue(TIME);
    vi.stubGlobal('fetch', async (url) => {
        asked.push(String(url));
        const name = String(url).split('/').pop();
        return (answers[name] || body(BYTES[name]))();
    });
    return loadDemoRun();
};
const refused = (names) => loadWith(Object.fromEntries(names.map((name) => [name, status(403)])));

// The reference: the same files without `gone`, picked as a folder.
const pickedWithout = (gone) => makeRunFromEntries(ALL.filter((name) => !gone.includes(name)).map((name) => ({
    path: `Demo/${name}`, file: new File([BYTES[name]], name, { lastModified: TIME })
})));
// A run with each file's name, size and time in place of the File object.
const plain = (run) => JSON.parse(JSON.stringify(run, (key, value) => (
    value instanceof File ? { name: value.name, size: value.size, lastModified: value.lastModified } : value
)));

afterEach(() => {
    vi.unstubAllGlobals();
    vi.restoreAllMocks();
});

describe('the Demo without some of its files', () => {
    it('with all ten: the run of a picked folder, nothing added, each file asked for once under its own name', async () => {
        const asked = [];
        const run = await loadWith({}, asked);
        expect(plain(run)).toEqual(plain(await pickedWithout([])));
        expect(run).not.toHaveProperty('demoNotice');
        expect(asked).toEqual(ALL.map((name) => `/demo/${name}`));
        for (const file of run.allFiles) {
            expect(await file.sourceFile.text()).toBe(BYTES[file.name].toString('utf8'));
        }
    });

    it.each([
        ['GTS_250K.dat', 'the run settings are missing'],
        ['GTS_250K-00.log', 'the χ² history is incomplete'],
        ['GTS_250K-01.log', 'the χ² history is incomplete'],
        ['GTS_250K-02.log', 'the χ² history is incomplete'],
        ['GTS_250K_FQ1.csv', 'the F(Q) plot is missing'],
        ['GTS_250K_FQ1partials.csv', 'no plot or analysis needs it'],
        ['GTS_250K_FT_XFQ1.csv', 'the xPDF plot is missing'],
        ['GTS_250K_PDFpartials.csv', 'the partial g(r) is missing'],
        ['GTS_250K_XFQ1.csv', 'no plot or analysis needs it'],
    ])('without %s: %s', async (name, cost) => {
        const { demoNotice, ...run } = await refused([name]);
        expect(demoNotice).toBe(`The Demo opened without ${name} (403): ${cost}.`);
        expect(plain(run)).toEqual(plain(await pickedWithout([name])));
    });

    it('without any two of them: the picked folder without the two, both named', async () => {
        for (const [index, first] of OTHERS.entries()) {
            for (const second of OTHERS.slice(index + 1)) {
                const { demoNotice, ...run } = await refused([first, second]);
                expect(demoNotice).toContain(`without ${first} and ${second} (403): `);
                expect(plain(run)).toEqual(plain(await pickedWithout([first, second])));
            }
        }
    });

    it.each([
        [['GTS_250K.dat', 'GTS_250K_FQ1.csv'], 'the run settings and the F(Q) plot are missing'],
        [['GTS_250K.dat', 'GTS_250K-01.log'], 'the run settings are missing, and the χ² history is incomplete'],
        [['GTS_250K-00.log', 'GTS_250K-02.log'], 'the χ² history is incomplete'],
        [['GTS_250K-00.log', 'GTS_250K-01.log', 'GTS_250K-02.log'], 'the χ² history is missing'],
        [['GTS_250K_FQ1partials.csv', 'GTS_250K_XFQ1.csv'], 'no plot or analysis needs them'],
        [['GTS_250K_FQ1partials.csv', 'GTS_250K_FQ1.csv'], 'the F(Q) plot is missing'],
        // Either F(Q) file serves the check of the xPDF's transform; without both there is none.
        [['GTS_250K_FQ1.csv', 'GTS_250K_XFQ1.csv'], 'the F(Q) plot and the check of the xPDF transform are missing'],
        [['GTS_250K_FQ1.csv', 'GTS_250K_FT_XFQ1.csv', 'GTS_250K_XFQ1.csv'], 'the F(Q) plot and the xPDF plot are missing'],
        [OTHERS, 'the run settings, the χ² history, the F(Q) plot, the xPDF plot and the partial g(r) are missing'],
    ])('without %j: %s', async (names, cost) => {
        const { demoNotice } = await refused(names);
        expect(demoNotice.split(' (403): ')[1]).toBe(`${cost}.`);
    });

    it.each([
        ['a refusal', status(403), '403'],
        ['a lost connection', offline, 'no connection'],
        ['a connection lost half way', cutOff, 'no connection'],
        ['a web page with status 200', body('<!DOCTYPE html><html><body>Blocked</body></html>'), 'a web page came instead'],
        ['a web page after a byte order mark, blank lines and a comment', body('﻿\r\n\r\n<!-- filter --><HTML>'), 'a web page came instead'],
        ['an empty answer', body(''), 'empty'],
        ['an answer of blank lines', body('\r\n \n'), 'empty'],
    ])('%s counts as not loaded', async (_, answer, reason) => {
        const { demoNotice, ...run } = await loadWith({ 'GTS_250K.dat': answer });
        expect(demoNotice).toBe(`The Demo opened without GTS_250K.dat (${reason}): the run settings are missing.`);
        expect(plain(run)).toEqual(plain(await pickedWithout(['GTS_250K.dat'])));
        await expect(loadWith({ [MODEL]: answer })).rejects.toThrow(`Could not load demo file ${MODEL} (${reason})`);
    });

    it('names each reason when the files fail for different ones', async () => {
        const { demoNotice } = await loadWith({
            'GTS_250K.dat': status(403), 'GTS_250K-00.log': offline, 'GTS_250K-01.log': status(403)
        });
        expect(demoNotice).toContain('without GTS_250K.dat and GTS_250K-01.log (403) and GTS_250K-00.log (no connection): ');
    });

    it('is an error when nothing loads', async () => {
        await expect(refused(ALL)).rejects.toThrow(`Could not load demo file ${MODEL} (403)`);
    });
});
