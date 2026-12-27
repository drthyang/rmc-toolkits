// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { useMemo } from 'react';
import { labelWarningsOf } from './siteLabels';
import { useIssueSet } from './ui';

/**
 * List the label warnings (siteLabels.js) of the payloads this page shows numbers of
 * in its Problems section, each once, under `key`.
 */
const useLabelIssues = (key, ...payloads) => {
    const text = labelWarningsOf(...payloads).join('\n');
    const items = useMemo(() => text.split('\n').filter(Boolean).map((message, index) => ({
        key: String(index), message, severity: 'warning', source: 'Atom labels'
    })), [text]);
    useIssueSet(key, items);
};

export default useLabelIssues;
