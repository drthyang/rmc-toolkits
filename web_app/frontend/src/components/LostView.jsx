// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// What a 3D view shows in place of its drawing when the browser has stopped it
// (useSceneRenderer.js): one plain line and a way back. Goes inside the view's
// `ui-stage`, which must be positioned.

import React from 'react';
import { Pill } from '../ui';

const LostView = ({ view }) => {
    if (view.state === 'ok') return null;
    return (
        <div className="ui-stage-notice" role="status">
            <p>
                {view.state === 'lost'
                    ? 'The browser stopped this 3D view.'
                    : 'The browser cannot draw this 3D view now. Close other tabs with 3D views, or reload the page.'}
            </p>
            <Pill tint onClick={view.redraw}>Draw again</Pill>
        </div>
    );
};

export default LostView;
