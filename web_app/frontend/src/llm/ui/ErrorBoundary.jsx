// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { Component } from 'react';

// Shared with the host. Keep healthy children mounted as their inputs change.
export default class ErrorBoundary extends Component {
    state = { failed: false };

    static getDerivedStateFromError() {
        return { failed: true };
    }

    componentDidCatch() {
        this.props.onFailure?.();
    }

    componentDidUpdate(previous, previousState) {
        // Only a failure that was already showing gets another attempt.
        if (previousState.failed && this.state.failed && previous.resetKey !== this.props.resetKey) this.retry();
    }

    retry = () => this.setState({ failed: false });

    render() {
        return this.state.failed ? this.props.fallback(this.retry) : this.props.children;
    }
}
