// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// The Problems section lists a model's label warnings on the pages that show
// numbers made with the atom labels, and nowhere else. The files are the ones
// of siteLabels.test.js; the 3D panels and plots are stubbed.

import { act } from 'react';
import { createRoot } from 'react-dom/client';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import fixture from '../../__tests__/fixtures/site_labels_fixture.json';

const cloud = vi.hoisted(() => ({ value: null }));
vi.mock('../../useSiteCloud', () => ({ default: () => cloud.value }));
for (const panel of ['../OrientationView', '../SiteStructurePanel', '../FoldedCellPanel', '../InteractivePlot']) {
    vi.doMock(panel, () => ({ default: () => null }));
}
// No WebGL here: the density view says so and stays empty.
vi.mock('three', async (original) => ({
    ...(await original()), WebGLRenderer: class { constructor() { throw new Error('no WebGL'); } }
}));

const { IssueScope, IssueStoreProvider, PageIssues } = await import('../../ui');
const { structureFromRmc6f } = await import('../../browserData');
const { handlePcaMessage } = await import('../../workers/pcaKdeWorker');
const { default: ModelSummary } = await import('../ModelSummary');
const { default: OrientationPage } = await import('../OrientationPage');
const { default: PcaKdePage } = await import('../PcaKdePage');
const { default: BondGeometryPage } = await import('../BondGeometryPage');

const WRONG = 'wrong cell on one atom';
const PARTIAL = 'a third labelled';
const sentences = (name) => fixture.cases.find((entry) => entry.name === name).sentences;
const structureOf = (name) => structureFromRmc6f({ text: fixture.files[name], path: 'run/box.rmc6f' }, 100);
const runOf = (name) => ({ name: 'run', files: [], structure: structureOf(name), structureFile: null, structurePath: 'run/box.rmc6f' });
const PAGES = {
    'PCA Ellipsoid': () => <PcaKdePage directory="." />,
    'Displacement Directions': () => <OrientationPage directory="." localRun={null} />,
    'Bond Geometry': (name) => <BondGeometryPage directory="." localRun={runOf(name)} />
};

describe('label warnings in the Problems section', () => {
    let container;
    let root;
    beforeEach(() => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        container = document.createElement('div');
        document.body.appendChild(container);
        root = createRoot(container);
    });
    afterEach(() => {
        act(() => root.unmount());
        container.remove();
    });
    const show = (children) => act(async () => root.render(
        <IssueStoreProvider><IssueScope page="page">{children}</IssueScope></IssueStoreProvider>
    ));
    const listed = (name) => {
        const shown = container.querySelector('.ui-issues')?.textContent ?? '';
        expect(shown.split('Atom labels').length - 1).toBe(sentences(name).filter((text) => shown.includes(text)).length);
        return sentences(name).filter((text) => shown.includes(text));
    };
    const requestOf = (name) => (kind, params) => handlePcaMessage({ kind, ...params }, async () => fixture.files[name]);
    const withSites = async (name, sitesError = null) => {
        const request = requestOf(name);
        cloud.value = {
            sites: await request('sites'), sitesError, loadingSites: false, selectedRef: null, setSelectedRef: () => {},
            selectedEllipsoid: null, requestPca: request, localFile: null, rmc6fText: null, ready: true,
            unitCell: null, datasetKey: name
        };
    };

    it('on the model card with a space group, and only there', async () => {
        const card = (props) => show(<><PageIssues /><ModelSummary {...props} /></>);
        await card({ structure: structureOf(WRONG) });
        expect(sentences(WRONG)).toHaveLength(2);
        expect(listed(WRONG)).toEqual(sentences(WRONG));
        await card({ structure: structureOf(WRONG), showSymmetry: false });
        expect(listed(WRONG)).toEqual([]);
        await card({ structure: structureOf(PARTIAL) });
        expect(listed(PARTIAL)).toEqual(sentences(PARTIAL));
        // Above the space-group finder's cap the card shows no group.
        await card({ structure: { ...structureOf(WRONG), basis: null, basisOmitted: { sites: 5000, cap: 1000 } } });
        expect(listed(WRONG)).toEqual([]);
    });

    it.each(Object.keys(PAGES))('on the %s page, when its sites come from the labels', async (page) => {
        await withSites(WRONG);
        await show(PAGES[page](WRONG));
        expect(listed(WRONG)).toEqual(sentences(WRONG));
        // The sites of a failed read are not shown, nor what was said about them.
        await withSites(WRONG, 'The run could not be read.');
        await show(PAGES[page](WRONG));
        expect(listed(WRONG)).toEqual([]);
        // Half the atoms or fewer labelled: the sites are rebuilt without the labels.
        await withSites(PARTIAL);
        await show(PAGES[page](PARTIAL));
        expect(listed(PARTIAL)).toEqual([]);
    });

    it.each(['PCA Ellipsoid', 'Displacement Directions'])('on the %s page, when the site on screen was read later than the table', async (page) => {
        await withSites('honest');
        cloud.value = { ...cloud.value, selectedRef: 1, requestPca: requestOf(WRONG) };
        await show(PAGES[page](WRONG));
        await vi.waitFor(async () => {
            await act(async () => {});
            expect(listed(WRONG)).toEqual(sentences(WRONG));
        });
    });
});
