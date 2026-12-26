// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// Bond Geometry on a picked folder with Live Data while RMCProfile writes: the
// folder changes every few seconds, and a large model takes longer to read
// than that. A read under way for the open model finishes and its card shows;
// only a new save of the model, another run or a failed read is read again.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';

vi.mock('../../useSiteCloud', () => ({
    default: ({ localRun }) => ({
        sites: null, sitesError: null, loadingSites: false, requestPca: vi.fn(), ready: true, rmc6fText: 'x',
        localFile: localRun?.structureFile?.sourceFile ?? null, datasetKey: localRun?.runId ?? null,
    }),
}));
vi.mock('../FoldedCellPanel', () => ({ default: () => null }));
vi.mock('../InteractivePlot', () => ({ default: () => null }));
vi.mock('../ModelSummary', () => ({ default: ({ structure }) => <output>{structure.save}</output> }));

const { default: BondGeometryPage } = await import('../BondGeometryPage');
const { fileSignature } = await import('../../browserData');
const { withReadModel } = await import('../../modelFile');

const POLL = 3000;

// A worker as the browser runs it: one read at a time, in the order posted,
// each `readTime` ms long, none after terminate(). `reads` are those begun.
let readTime;
let reads;
let posted;
class ReadingWorker {
    constructor(url) { this.url = String(url); this.queue = []; this.listeners = new Set(); }
    addEventListener(type, listener) { if (type === 'message') this.listeners.add(listener); }
    removeEventListener(_, listener) { this.listeners.delete(listener); }
    postMessage(message) {
        if (!this.url.includes('localStructureWorker')) return;
        posted.push(message.file.sourceFile.save);
        this.queue.push(message);
        if (this.queue.length === 1) this.next();
    }
    next() {
        const [{ id, file }] = this.queue;
        reads.push(file.sourceFile.save);
        this.timer = setTimeout(() => {
            const { save, fails } = file.sourceFile;
            const data = fails ? { id, error: 'could not be read' } : { id, result: { save } };
            [...this.listeners].forEach((listener) => listener({ data }));
            this.onmessage?.({ data });
            this.queue.shift();
            if (this.queue.length) this.next();
        }, readTime);
    }
    terminate() { clearTimeout(this.timer); this.queue = []; this.listeners.clear(); }
}

describe('Bond Geometry while a picked folder changes', () => {
    let container;
    let root;
    let folder;
    let run;
    let signature;

    beforeEach(() => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        vi.useFakeTimers();
        vi.stubGlobal('Worker', ReadingWorker);
        readTime = 10_000;
        reads = [];
        posted = [];
        folder = { name: 'a', save: 1, log: 1, fails: false };
        run = null;
        signature = null;
        container = document.body.appendChild(document.createElement('div'));
        root = createRoot(container);
    });
    afterEach(() => {
        act(() => root.unmount());
        container.remove();
        vi.useRealTimers();
        vi.unstubAllGlobals();
    });

    // What App makes of the folder: new objects for every file of a changed
    // one, the model's kept by withReadModel under Live Data.
    const walk = () => {
        const { name, save, log, fails } = folder;
        const path = (file) => `${name}/${file}`;
        const files = [
            { name: 'box.rmc6f', path: path('box.rmc6f'), type: 'file', plotKind: null, modified: save, size: 9, sourceFile: { save: `${name}${save}`, fails } },
            { name: 'box-00.log', path: path('box-00.log'), type: 'file', plotKind: 'r_value', modified: log, size: log },
        ];
        return { files, structureFile: files[0] };
    };
    const show = () => act(async () => { root.render(<BondGeometryPage directory="." localRun={run} />); });
    const open = async (name = folder.name) => {
        folder = { ...folder, name };
        const next = walk();
        signature = fileSignature(next.files);
        run = { ...next, runId: (run?.runId ?? 0) + 1 };
        await show();
    };
    const poll = async () => {
        await act(async () => { await vi.advanceTimersByTimeAsync(POLL); });
        const next = walk();
        if (fileSignature(next.files) === signature) return;
        signature = fileSignature(next.files);
        run = { ...withReadModel(next, run), runId: run.runId };
        await show();
    };
    const polls = async (count, change = () => {}) => {
        for (let i = 0; i < count; i += 1) {
            change(i);
            await poll();
        }
    };
    const growLog = () => { folder = { ...folder, log: folder.log + 1 }; };
    const save = () => { folder = { ...folder, save: folder.save + 1, fails: false }; };
    const card = () => container.querySelector('output')?.textContent ?? null;

    it('shows a model that takes longer to read than the log takes to grow, read once', async () => {
        await open();
        await polls(3, growLog);
        expect(card()).toBeNull();
        await polls(1, growLog);
        expect(card()).toBe('a1');
        await polls(6, growLog);
        expect(card()).toBe('a1');
        expect(posted).toEqual(['a1']);
    });

    it('reads a model replaced during the read, once, and never shows the one before', async () => {
        await open();
        await polls(2, growLog);
        save();
        const seen = new Set();
        await polls(8, () => { growLog(); seen.add(card()); });
        expect(card()).toBe('a2');
        expect([...seen]).toEqual([null, 'a2']);
        expect(posted).toEqual(['a1', 'a2']);
    });

    it('goes straight to the second of two quick saves', async () => {
        await open();
        await polls(4);
        expect(card()).toBe('a1');
        await polls(2, save);
        // Its own reading time and no more: the read of the save between is dropped.
        await polls(4, growLog);
        expect(card()).toBe('a3');
        expect(posted).toEqual(['a1', 'a2', 'a3']);
    });

    it('reads a file it could not read once more at the next change, not before', async () => {
        folder.fails = true;
        await open();
        await polls(6);
        expect(card()).toBeNull();
        expect(posted).toEqual(['a1']);
        // The same save, whole this time.
        folder.fails = false;
        growLog();
        await polls(5);
        expect(card()).toBe('a1');
        expect(posted).toEqual(['a1', 'a1']);
    });

    it('drops the read of a folder that is no longer open', async () => {
        await open();
        await polls(2, growLog);
        await open('b');
        await polls(1);
        expect(card()).toBeNull();
        await polls(3, growLog);
        expect(card()).toBe('b1');
        expect(posted).toEqual(['a1', 'b1']);
    });

    it('shows the model the folder holds, whatever the order of saves, log lines, bad reads and folders', async () => {
        let seed = 7;
        const random = (below) => { seed = (seed * 16807) % 2147483647; return seed % below; };
        for (let round = 0; round < 12; round += 1) {
            readTime = [100, 4000, 10_000][random(3)];
            posted = [];
            await open(`r${round}-`);
            let changes = 1;
            for (let i = 0; i < 12; i += 1) {
                const event = random(8);
                if (event === 0) { save(); changes += 1; }
                else if (event === 1) { folder = { ...folder, save: folder.save + 1, fails: true }; changes += 1; }
                else if (event === 2) { await open(`r${round}-${i}-`); changes += 1; }
                else if (event < 7) growLog();
                if (folder.fails) changes += 1;
                await poll();
                // Never another model than the open one of this moment.
                expect([null, `${folder.name}${folder.save}`]).toContain(card());
            }
            folder.fails = false;
            // A bad read may still be under way: its end, the next change, a good one.
            await polls(9, growLog);
            expect(card()).toBe(`${folder.name}${folder.save}`);
            expect(posted.length).toBeLessThanOrEqual(changes + 1);
        }
    }, 30_000);
});
