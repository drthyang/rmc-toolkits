// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// A picked folder's model file that a page could not read is handed out as a
// new object at the next change of the folder (withReadModel), so that page
// tries once more; until then it is not read again. The Dashboard's own read is
// in DashboardModelSwitch.test.jsx.

import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';

vi.mock('axios', () => ({ default: { get: vi.fn(), isCancel: () => false } }));
vi.mock('../ModelSummary', () => ({ default: () => null }));

const { default: StructurePage } = await import('../StructurePage');
const { default: useSiteCloud } = await import('../../useSiteCloud');
const { withReadModel } = await import('../../modelFile');
const { IssueScope, IssueStoreProvider } = await import('../../ui');

const runOf = (text = async () => 'x') => ({
    runId: 1, files: [], structureFile: { path: 'p/a.rmc6f', modified: 1, size: 1, sourceFile: Object.assign(new File(['x'], 'a.rmc6f'), { text }) }
});
let container;
let root;
let workers;

beforeEach(() => {
    globalThis.IS_REACT_ACT_ENVIRONMENT = true;
    workers = [];
    vi.stubGlobal('Worker', class {
        constructor(url) { this.url = String(url); this.posted = []; workers.push(this); }
        postMessage(message) { this.posted.push(message); }
        terminate() {}
    });
    container = document.createElement('div');
    document.body.appendChild(container);
    root = createRoot(container);
});
afterEach(() => {
    act(() => root.unmount());
    container.remove();
    vi.unstubAllGlobals();
});

it('Atomic Density: marks the file whose read failed, and only that one', async () => {
    const show = (run) => act(async () => {
        root.render(<IssueStoreProvider><IssueScope page="structure"><StructurePage localRun={run} theme="light" /></IssueScope></IssueStoreProvider>);
    });
    const [first, next] = [runOf(), runOf()];
    await show(first);
    expect(withReadModel(next, first).structureFile).toBe(first.structureFile);
    const worker = workers.find(({ url }) => url.includes('localStructureWorker'));
    act(() => worker.onmessage({ data: { id: worker.posted[0].id, error: 'could not be read' } }));
    expect(container.textContent).toContain('could not be read');
    expect(withReadModel(next, first)).toBe(next);
    await show(next);
    expect(worker.posted).toHaveLength(2);
    expect(withReadModel(runOf(), next).structureFile).toBe(next.structureFile);
});

it('the site pages: mark the file whose read failed', async () => {
    let hook;
    const Probe = ({ run }) => { hook = useSiteCloud({ directory: 'p', localRun: run }); return null; };
    const [first, next] = [runOf(async () => { throw new Error('gone'); }), runOf()];
    await act(async () => { root.render(<Probe run={first} />); });
    expect(hook.sitesError).toBe('Could not read the structure file.');
    expect(withReadModel(next, first)).toBe(next);
    await act(async () => { root.render(<Probe run={next} />); });
    expect(hook.rmc6fText).toBe('x');
    expect(withReadModel(runOf(), next).structureFile).toBe(next.structureFile);
});
