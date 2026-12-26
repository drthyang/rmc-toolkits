// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { useMemo } from 'react';
import { useIssueSet } from './ui';

/** List a model's label warnings (siteLabels.js) in this page's Problems section, under `key`. */
const useLabelIssues = (key, warnings) => {
    const items = useMemo(() => (warnings ?? []).map((message, index) => ({
        key: String(index), message, severity: 'warning', source: 'Atom labels'
    })), [warnings]);
    useIssueSet(key, items);
};

export default useLabelIssues;
