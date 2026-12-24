// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// Live Data on a picked folder with two run folders: the first χ² log of the
// other run makes that run's model the open one, though neither .rmc6f changed.
// The card, the notice and what the Copilot is handed move to it together: a
// structure is never paired with the other run's partials, at any moment.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import { makeRunFromEntries, structureFromRmc6f } from '../../browserData';
import { copilotRun } from '../../copilotRun';
import { withReadModel } from '../../modelFile';
import { buildRunContext } from '../../llm/context/runContext';
import { inventedRun } from '../../__tests__/fixtures/twoRunFolders';

const state = vi.hoisted(() => ({ card: null, stale: false, reads: [] }));

vi.mock('../InteractivePlot', () => ({ default: () => <div className="interactive-plot" /> }));
vi.mock('../ModelSummary', () => ({
    default: ({ structure, stale }) => {
        state.card = structure?.source ?? null;
        state.stale = stale;
        return null;
    },
}));
vi.mock('../../llm', async (importOriginal) => ({ ...(await importOriginal()), WatchdogBadge: () => null }));

const { default: Dashboard } = await import('../Dashboard');
const { IssueScope, IssueStoreProvider } = await import('../../ui');

const A = 'picked/a/aa.rmc6f';
const B = 'picked/b/bb.rmc6f';

describe('Dashboard Live Data: another run\'s model opens', () => {
    let container;
    let root;
    let published;

    beforeEach(() => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        state.card = null;
        state.reads = [];
        published = [];
        // A structure worker whose reads end when the test says (finish).
        globalThis.Worker = class {
            postMessage({ file }) {
                const read = { path: file.path, ended: false };
                read.finish = async () => {
                    const text = await file.sourceFile.text();
                    if (read.ended) return;
                    try {
                        this.onmessage({ data: { result: structureFromRmc6f({ ...file, text }) } });
                    } catch (error) {
                        this.onmessage({ data: { error: error.message } });
                    }
                };
                read.fail = () => this.onerror();
                this.read = read;
                state.reads.push(read);
            }
            terminate() { this.read.ended = true; }
        };
        container = document.createElement('div');
        document.body.appendChild(container);
        root = createRoot(container);
    });

    afterEach(() => {
        act(() => root.unmount());
        container.remove();
        delete globalThis.Worker;
    });

    const both = () => [
        ...inventedRun('picked/a', 'aa', 1.97, { withLog: false }),
        ...inventedRun('picked/b', 'bb', 1.77, { withLog: false })
    ];
    const logOf = (folder, stem) => inventedRun(folder, stem, 1.9).find(({ path }) => path.endsWith('.log'));

    // The folder as Live Data hands it over: the same run id at every change.
    const show = async (entries, runId = 'local-1') => {
        const run = { ...(await makeRunFromEntries(entries)), runId };
        await act(async () => {
            root.render(
                <IssueStoreProvider>
                    <IssueScope page="dashboard">
                        <Dashboard directory="." localRun={run} wantAssistantData onRunChange={(next) => published.push(next)} />
                    </IssueScope>
                </IssueStoreProvider>
            );
        });
        await act(async () => { await new Promise((resolve) => { setTimeout(resolve, 20); }); });
    };
    const finish = (index) => act(async () => { await state.reads[index].finish(); });
    const notice = () => [...container.querySelectorAll('.ui-issue--warning .ui-issue__text')].map((row) => row.textContent);
    // What the Copilot holds: the folder of its structure, and of its partials.
    const handed = (run = published.at(-1)) => {
        const { props } = copilotRun(run);
        const folder = (path) => path?.split('/')[1] ?? null;
        return {
            structure: folder(props.structure?.source),
            partials: folder(props.plotFiles.find((file) => file.plotKind === 'pdf_partials')?.path),
            pair: buildRunContext(props).pair_correlations?.find((entry) => entry.pair === 'Kr-Ne')
        };
    };
    const neverMixed = () => published.filter(Boolean).forEach((run) => {
        const { structure, partials } = handed(run);
        if (structure && partials) expect(partials).toBe(structure);
    });

    it('reads the model that is open now, and never pairs one run\'s structure with the other\'s partials', async () => {
        await show(both());
        await finish(0);
        expect(state.card).toBe(A);
        expect(notice()).toEqual(['Model from “a”, charts mixed.']);
        expect(handed()).toMatchObject({ structure: 'a', partials: 'a', pair: { avg_structure_d_A: 1.97 } });

        await show([...both(), logOf('picked/b', 'bb')]);
        // Being read: the notice names b, so a's model is off the page.
        expect(state.reads.map(({ path }) => path)).toEqual([A, B]);
        expect(state.card).toBeNull();
        expect(notice()).toEqual(['Model from “b”, charts mixed.']);
        expect(handed()).toMatchObject({ structure: null, partials: 'b' });

        await finish(1);
        expect(state.card).toBe(B);
        expect(handed()).toMatchObject({ structure: 'b', partials: 'b', pair: { avg_structure_d_A: 1.77 } });
        neverMixed();
    });

    it('drops the "previous read" mark of the first model with it', async () => {
        await show(both());
        await finish(0);
        // The first model caught mid-save: its previous read stays, marked.
        const [model] = both();
        const text = await model.file.text();
        const cut = { path: A, file: new File([text.slice(0, text.lastIndexOf('\n'))], 'aa.rmc6f', { lastModified: 2 }) };
        const saving = [cut, ...both().slice(1)];
        await show(saving);
        await finish(1);
        expect([state.card, state.stale]).toEqual([A, true]);
        await show([...saving, logOf('picked/b', 'bb')]);
        expect([state.card, state.stale]).toEqual([null, false]);
    });

    it('lets the new model\'s read run on when the folder changes beside it', async () => {
        await show(both());
        await finish(0);
        const log = logOf('picked/b', 'bb');
        await show([...both(), log]);
        await show([...both(), log, logOf('picked/a', 'later')]);
        expect(state.reads.map(({ path, ended }) => [path, ended])).toEqual([[A, true], [B, false]]);
        await finish(1);
        expect(state.card).toBe(B);
        neverMixed();
    });

    it('shows a large first model though the folder changes faster than it is read', async () => {
        const run = inventedRun('picked', 'box', 1.77, { withLog: false });
        await show(run);
        for (const name of ['box', 'late', 'later']) await show([...run, logOf('picked', name)]);
        expect(state.reads).toHaveLength(1);
        await finish(0);
        expect(state.card).toBe('picked/box.rmc6f');
        expect(container.textContent).not.toContain('Loading structure…');
    });

    it('drops the read of a model saved again, and of the run before', async () => {
        const run = inventedRun('picked', 'box', 1.77, { withLog: false });
        const saved = run.map((entry) => (entry.path.endsWith('.rmc6f')
            ? { ...entry, file: new File([entry.file], entry.file.name, { lastModified: 2 }) }
            : entry));
        await show(run);
        await show(saved);
        expect(state.reads.map(({ ended }) => ended)).toEqual([true, false]);
        // The same folder picked again is a new run: read again.
        await show(saved, 'local-2');
        expect(state.reads.map(({ ended }) => ended)).toEqual([true, true, false]);
        await act(async () => { root.render(null); });
        expect(state.reads[2].ended).toBe(true);
    });

    it('stops saying that it loads when the plot files went away during their first parse', async () => {
        const runOf = async (entries) => ({ ...(await makeRunFromEntries(entries)), runId: 'local-1' });
        const [model, ...plots] = inventedRun('picked', 'box', 1.77, { withLog: false });
        const [first, second] = [await runOf([model, ...plots]), await runOf([model])];
        const page = (run) => <IssueStoreProvider><IssueScope page="dashboard"><Dashboard directory="." localRun={run} /></IssueScope></IssueStoreProvider>;
        act(() => root.render(page(first)));
        act(() => root.render(page(second)));
        await act(async () => { await new Promise((resolve) => { setTimeout(resolve, 20); }); });
        expect(container.textContent).toContain('No plot files in this folder.');
    });

    it('reads a model again after its read failed, at the next change of the folder', async () => {
        const run = inventedRun('picked', 'box', 1.77, { withLog: false });
        await show(run);
        await act(async () => { state.reads[0].fail(); });
        expect(state.card).toBeNull();
        await show([...run, logOf('picked', 'box')]);
        await finish(1);
        expect(state.card).toBe('picked/box.rmc6f');
    });

    it('reads the same folder again when it is picked again', async () => {
        const run = inventedRun('picked', 'box', 1.77);
        await show(run);
        await finish(0);
        await show(run, 'local-2');
        await finish(1);
        expect(state.card).toBe('picked/box.rmc6f');
    });

    it('clears the line of an unreadable save once a later one is being written', async () => {
        const [model, ...others] = inventedRun('picked', 'box', 1.77);
        const saved = (text, lastModified) => [{ path: model.path, file: new File([text], 'box.rmc6f', { lastModified }) }, ...others];
        const text = await model.file.text();
        await show([model, ...others]);
        await finish(0);
        await show(saved('Atoms:\n 1 Kr no\n', 2));
        await finish(1);
        await show(saved(text.slice(0, text.lastIndexOf('\n')), 3));
        await finish(2);
        expect([state.card, state.stale]).toEqual(['picked/box.rmc6f', true]);
        expect(container.querySelector('.ui-issue--error')).toBeNull();
    });

    it('marks a model file it could not read, for another attempt', async () => {
        const run = inventedRun('picked', 'box', 1.77);
        const [first, next] = [await makeRunFromEntries(run), await makeRunFromEntries(run.map((entry) => ({
            ...entry, file: new File([entry.file], entry.file.name, { lastModified: 1 })
        })))];
        expect(withReadModel(next, first)).not.toBe(next);
        await show(run);
        await act(async () => { state.reads[0].fail(); });
        expect(withReadModel(next, first)).toBe(next);
    });

    it('marks the model on screen as a previous read when the saved one cannot be read, or is gone', async () => {
        const run = inventedRun('picked', 'box', 1.77, { withLog: false });
        const others = run.filter(({ path }) => !path.endsWith('.rmc6f'));
        await show(run);
        await finish(0);
        await show([{ path: 'picked/box.rmc6f', file: new File(['Atoms:\n 1 Kr no\n'], 'box.rmc6f', { lastModified: 2 }) }, ...others]);
        await finish(1);
        const errors = () => container.querySelectorAll('.ui-issue--error').length;
        expect([state.card, state.stale, errors()]).toEqual(['picked/box.rmc6f', true, 1]);
        await show(run);
        expect([state.card, state.stale, errors()]).toEqual(['picked/box.rmc6f', false, 0]);
        await show(others);
        expect([state.card, state.stale]).toEqual(['picked/box.rmc6f', true]);
        expect(container.textContent).toContain('No model structure detected');
        await show(run);
        expect([state.card, state.stale]).toEqual(['picked/box.rmc6f', false]);
        expect(state.reads).toHaveLength(2);
    });

    it('goes back to the first model, still read, when the other run\'s log is gone again', async () => {
        await show(both());
        await finish(0);
        await show([...both(), logOf('picked/b', 'bb')]);
        expect(container.textContent).toContain('Loading structure…');
        await show(both());
        expect(state.card).toBe(A);
        expect(container.textContent).not.toContain('Loading structure…');
        expect(state.reads).toHaveLength(2);
        neverMixed();
    });

    it('shows no other run\'s model when the new one cannot be read', async () => {
        const broken = {
            path: B, file: new File(['Number of atoms: 1\nAtoms:\n   1   Kr  not a number\n'], 'bb.rmc6f', { lastModified: 1 })
        };
        const entries = both().map((entry) => (entry.path === B ? broken : entry));
        await show(entries);
        await finish(0);
        await show([...entries, logOf('picked/b', 'bb')]);
        await finish(1);
        expect(state.card).toBeNull();
        expect(handed()).toMatchObject({ structure: null, partials: 'b' });
        expect(container.querySelector('.ui-issue--error').textContent).toContain('picked/b/bb.rmc6f');
    });

    it('does not read an unchanged model again, and keeps it while its file is being replaced', async () => {
        const charts = inventedRun('picked/older', 'old', 1.97, { withModel: false, withLog: false });
        const run = () => [...charts, ...inventedRun('picked', 'box', 1.77, { withLog: false })];
        await show(run());
        await finish(0);
        await show([...run(), logOf('picked', 'box')]);
        expect(state.reads).toHaveLength(1);
        await show(run().filter(({ path }) => !path.endsWith('.rmc6f')));
        expect(state.card).toBe('picked/box.rmc6f');
        // Still beside its own partials.
        const { avg_structure_d_A: average, gr_peaks_A: [peak] } = handed().pair;
        expect(average).toBe(1.77);
        expect(Math.abs(peak.r - 1.77)).toBeLessThan(0.02);
    });

    it('says that a second run folder appeared while the first is open', async () => {
        const first = inventedRun('picked/a', 'aa', 1.97);
        await show(first);
        expect(notice()).toEqual([]);
        await show([...first, ...inventedRun('picked/b', 'bb', 1.77, { withLog: false })]);
        expect(notice()).toEqual(['Model from “a”, charts mixed.']);
    });
});
