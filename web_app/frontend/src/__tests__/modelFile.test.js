// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Which model of a server folder is open, from its listing: the table is the
// server's own answers (tests/generate_open_model_fixture.py). And when the
// pages are told of another configuration: once per change, whatever the order
// in which the listings and the structure answers arrive.

import { describe, expect, it } from 'vitest';
import { fileSignature, makeRunFromEntries } from '../browserData';
import { listedModel, markUnread, serverConfiguration, withReadModel } from '../modelFile';
import table from './fixtures/open_model_fixture.json';

const named = (path) => path?.split('/').at(-1) ?? null;

describe('the open model of a server folder', () => {
    it.each(table.filter((row) => row.predictable))('$case', async ({ listing, model }) => {
        expect(named(listedModel(listing))).toBe(model);
        expect(named(listedModel([...listing].reverse()))).toBe(model);
        // A picked folder with the same files opens the same one.
        const entries = listing.filter((file) => file.type === 'file').map(({ name, size }) => ({
            path: `run/${name}`, file: new File([size && name.endsWith('.rmc6f') ? 'Atoms:\n' : ''], name)
        }));
        if (entries.length) expect((await makeRunFromEntries(entries)).structureFile?.name ?? null).toBe(model);
    });

    it('is settled by the server\'s answer where a listing cannot tell', () => {
        const [{ listing, model }] = table.filter((row) => !row.predictable);
        expect(named(listedModel(listing))).not.toBe(model);
        const read = { listing: fileSignature(listing), path: `/run/${model}` };
        expect(named(serverConfiguration({}, 'run', listing, read).path)).toBe(model);
    });
});

// A folder as App sees it: check() is one listing, answer() one structure
// answer for the listing the Dashboard had, told how often the pages were told.
const watched = () => {
    let known = { directory: null };
    let read = null;
    return {
        told: 0,
        check(listing) {
            const next = serverConfiguration(known, 'run', listing, read);
            if (known.directory && (known.saves !== next.saves || known.path !== next.path)) this.told += 1;
            known = next;
            return named(next.path);
        },
        answer(listing, name) { read = { listing: fileSignature(listing), path: `/run/${name}` }; },
    };
};
const listingOf = (...names) => names.map((name) => ({
    name, path: `/run/${name}`, type: 'file', plotKind: null, modified: 1, size: 9
}));

describe('another configuration of a server folder', () => {
    const [a, b] = ['a.rmc6f', 'b.rmc6f'];
    const before = listingOf(a, b);
    const after = listingOf(a, b, 'b-00.log');

    it('is told once, wherever the structure answers fall', () => {
        for (const answers of [[], [0], [1], [0, 1], [2], [0, 2], [0, 1, 2]]) {
            const folder = watched();
            const at = (step, listing, name) => { if (answers.includes(step)) folder.answer(listing, name); };
            folder.check(before);
            at(0, before, a);
            // The Dashboard's own poll can come before the app's.
            at(1, after, b);
            expect(folder.check(after)).toBe(b);
            // A late answer about the listing before.
            at(2, before, a);
            folder.check(after);
            folder.answer(after, b);
            folder.check(after);
            expect([answers, folder.told]).toEqual([answers, 1]);
        }
    });

    it('is one change when a new model and its log arrive together', () => {
        const folder = watched();
        folder.check(listingOf(a));
        folder.answer(listingOf(a), a);
        folder.check(after);
        folder.answer(after, b);
        folder.check(after);
        expect(folder.told).toBe(1);
    });

    it('settles once where the server reads another model than listed, and stays quiet as logs grow', () => {
        const folder = watched();
        expect(folder.check(before)).toBe(a);
        folder.answer(before, b);
        expect(folder.check(before)).toBe(b);
        expect(folder.told).toBe(1);
        for (let size = 1; size < 5; size += 1) {
            const grown = [...before, { ...listingOf('x.log')[0], size }];
            expect(folder.check(grown)).toBe(b);
            folder.answer(grown, b);
            expect(folder.check(grown)).toBe(b);
        }
        expect(folder.told).toBe(1);
        // The server moves to another one the listing does not show.
        const third = [...before, ...listingOf('c.rmc6f')];
        folder.check(third);
        folder.answer(third, 'c.rmc6f');
        expect(folder.check(third)).toBe('c.rmc6f');
    });

    it('ends on the server\'s model after any order of checks and answers', () => {
        let seed = 7;
        const random = (n) => { seed = (seed * 1103515245 + 12345) % 2147483648; return Math.floor((seed / 2147483648) * n); };
        for (let round = 0; round < 300; round += 1) {
            const folder = watched();
            // The disk, with the model the server reads there (now and then not the listed one).
            const states = Array.from({ length: 4 }, (_, i) => {
                const listing = listingOf(a, b, ...(random(2) ? ['b-00.log'] : []), `n${i}.csv`);
                return { listing, model: random(4) ? named(listedModel(listing)) : [a, b][random(2)] };
            });
            let disk = states[0];
            let held = disk;
            folder.check(disk.listing);
            for (let step = 0; step < 12; step += 1) {
                const act = random(4);
                if (act === 0) disk = states[random(4)];
                if (act === 1) held = disk;
                if (act === 2) folder.answer(held.listing, held.model);
                if (act === 3) folder.check(disk.listing);
            }
            folder.answer(disk.listing, disk.model);
            expect(folder.check(disk.listing)).toBe(disk.model);
            const { told } = folder;
            for (let i = 0; i < 3; i += 1) { folder.answer(disk.listing, disk.model); folder.check(disk.listing); }
            expect(folder.told).toBe(told);
        }
    });
});

describe('the model file of a picked folder that is read again', () => {
    const runOf = (modified) => ({ structureFile: { path: 'p/a.rmc6f', modified, size: 1, plotKind: null, sourceFile: new File(['x'], 'a.rmc6f') } });

    it('stays the same object for the same save, until a page could not read it', () => {
        const first = runOf(1);
        expect(withReadModel(runOf(1), first).structureFile).toBe(first.structureFile);
        const saved = runOf(2);
        expect(withReadModel(saved, first)).toBe(saved);
        markUnread(first.structureFile.sourceFile);
        const next = runOf(1);
        expect(withReadModel(next, first)).toBe(next);
        expect(withReadModel(next, null)).toBe(next);
        expect(withReadModel({ structureFile: null }, first).structureFile).toBeNull();
    });
});
