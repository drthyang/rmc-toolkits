// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import React from 'react';
import { EmptyState, InfoBadge, Page, PageIssues } from '../ui';
import AppFooter from './AppFooter';

/**
 * What the app shows before a run is open: one line on what it opens, the Demo
 * and where the files are read; the file names in full behind the `?`.
 *
 * @param {boolean} staticMode - the browser reads the files; otherwise the
 *        app's server does, on the machine it runs on.
 * @param {boolean} [loading]  - still looking whether the server's default
 *        folder exists.
 */
const FirstScreen = ({ staticMode, loading = false }) => (
    <Page wide>
        <PageIssues />
        {loading ? <EmptyState>Loading…</EmptyState> : (
            <EmptyState className="first-screen">
                Open the folder of an RMCProfile run (<code>.rmc6f</code>, <code>.log</code> and
                fit <code>.csv</code> files), or press <b>Demo</b> for an example. Your files
                are {staticMode ? 'read in this browser' : 'read by the app’s own server'}, not uploaded.{' '}
                <InfoBadge label="Which files, and where they go" align="end">
                    <p>
                        The app looks for the configuration (<code>name.rmc6f</code>), the χ² logs
                        (<code>name-01.log</code>) and the fits RMCProfile writes, for example F(Q)
                        and S(Q) (<code>_FQ1.csv</code>, <code>_SQ1.csv</code>), PDFs
                        (<code>_PDF1.csv</code>, <code>_Xray_PDF1.csv</code>, <code>_FT_XFQ1.csv</code>,{' '}
                        <code>_PDFpartials.csv</code>), Bragg (<code>_bragg.csv</code>) and EXAFS
                        (<code>-EXAFS-1_Q_OUTPUT.csv</code>, <code>-EXAFS-1_R_OUTPUT.csv</code>).
                        A folder with only some of them opens too.
                    </p>
                    {!staticMode && (
                        <p>The server reads folders of the computer it runs on, normally this one.</p>
                    )}
                    <p>
                        A cloud AI model, if you choose one, receives your questions, summaries, analysis
                        results and names (folder or its path, title, material, files), never the files
                        themselves.
                    </p>
                </InfoBadge>
            </EmptyState>
        )}
        <AppFooter />
    </Page>
);

export default FirstScreen;
