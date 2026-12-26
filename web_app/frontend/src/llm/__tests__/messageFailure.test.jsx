// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import CopilotView from '../components/CopilotView';

const chat = vi.hoisted(() => ({ breaks: { before: [] } }));
vi.mock('../useCopilot', () => ({ useCopilot: () => chat }));
vi.mock('../components/MarkdownMessage', () => ({
    default: ({ children }) => {
        if (children === chat.fail) throw new Error('formatter');
        return <b>{children}</b>;
    }
}));

let host, root, logged;
const turn = (text, streaming = false) => ({ items: [{ kind: 'text', text, streaming }], streaming });
const draw = () => act(async () => { root.render(<CopilotView connected />); });
const note = 'This text could not be formatted.';
const shown = { structure: { atomCount: 480 } };
const answer = () => host.querySelectorAll('.llm-bubble')[2];

beforeEach(async () => {
    globalThis.IS_REACT_ACT_ENVIRONMENT = true;
    logged = vi.spyOn(console, 'error').mockImplementation(() => {});
    host = document.body.appendChild(document.createElement('div'));
    root = createRoot(host);
    chat.turns = [{ role: 'user', content: 'First question' }, turn('First answer')];
    chat.live = null;
    chat.fail = null;
    await draw();
});
afterEach(() => {
    act(() => root.unmount());
    host.remove();
    logged.mockRestore();
});

it('keeps a failed answer as literal text beside the other answers and the focused draft', async () => {
    const box = host.querySelector('textarea');
    box.focus();
    await act(async () => {
        Object.getOwnPropertyDescriptor(HTMLTextAreaElement.prototype, 'value').set.call(box, 'Draft');
        box.dispatchEvent(new Event('input', { bubbles: true }));
    });
    chat.fail = '<i>plain</i> {{r1.count}}';
    chat.turns = [...chat.turns, turn(chat.fail), turn('Next answer')];
    await draw();
    expect(logged).toHaveBeenCalled();
    expect(answer().textContent).toContain('<i>plain</i> number missing');
    expect(answer().querySelector('br + small')?.textContent).toBe(note);
    expect(answer().textContent).toContain(note);
    expect(answer().querySelector('i')).toBeNull();
    expect([...host.querySelectorAll('.llm-bubble b')].map((node) => node.textContent)).toEqual(['First answer', 'Next answer']);
    expect(document.activeElement).toBe(box);
    expect(box.value).toBe('Draft');
});

it.each([
    [true, 'Atoms {{ctx.structure.atomCount}} here', 'Atoms 480 here'],
    [false, 'Atoms {{ctx.structure.atomCount}} here', 'Atoms 480 here'],
    [true, 'Atoms {{ctx.structure.atomCount}} and {{ctx.structure.at', 'Atoms 480 and '],
])('fills references in a failed answer (streaming %s) %s', async (streaming, text, expected) => {
    chat.fail = text;
    const reply = { ...turn(text, streaming), shown };
    if (streaming) chat.live = reply;
    else chat.turns = [...chat.turns, reply];
    await draw();
    expect(logged).toHaveBeenCalled();
    expect(answer().textContent).toBe(expected + note);
});

it('tries formatting again as an answer grows and keeps the finished text formatted', async () => {
    chat.fail = 'Part';
    chat.live = turn(chat.fail, true);
    await draw();
    expect(logged).toHaveBeenCalled();
    expect(answer().textContent).toContain(note);
    chat.live = turn('Part two', true);
    await draw();
    expect(answer().querySelector('b').textContent).toBe('Part two');
    chat.live = null;
    chat.turns = [...chat.turns, turn('Part two')];
    await draw();
    expect(answer().querySelector('b').textContent).toBe('Part two');
    expect(host.textContent).not.toContain(note);
});

it('isolates an outcome note and retries it when it changes', async () => {
    chat.fail = '<i>note</i> {{ctx.structure.atomCount}} and {{r2.value}}';
    const update = async (text) => {
        chat.turns = [{ ...turn('Answer'), shown, outcome: { status: 'partial', note: text } }];
        await draw();
        return host.querySelector('.llm-outcome-note');
    };
    const failed = await update(chat.fail);
    expect(logged).toHaveBeenCalled();
    expect(failed.textContent).toContain('<i>note</i> 480 and number missing');
    expect(failed.querySelector('br + small')?.textContent).toBe(note);
    expect(failed.textContent).toContain(note);
    expect(failed.querySelector('i')).toBeNull();
    expect(host.querySelector('.llm-bubble b').textContent).toBe('Answer');
    expect((await update('New note')).querySelector('b').textContent).toBe('New note');
});

it('shows the whole answer if formatting fails on opening its details', async () => {
    chat.fail = '## Details';
    const text = `Lead\n\n${chat.fail}`;
    chat.turns = [...chat.turns, turn(text)];
    await draw();
    await act(async () => { answer().querySelector('button').click(); });
    expect(logged).toHaveBeenCalled();
    expect(answer().textContent).toContain(text);
    expect(answer().textContent).toContain(note);
});

it('keeps the open thinking panel when the answer fails', async () => {
    const item = { kind: 'text', reasoning: 'Checking the box', streaming: true, text: 'Start' };
    chat.live = { items: [item], streaming: true };
    await draw();
    const toggle = host.querySelector('.llm-reasoning-toggle');
    await act(async () => { toggle.click(); });
    chat.fail = 'Answer';
    chat.live = { items: [{ ...item, text: chat.fail }], streaming: true };
    await draw();
    expect(logged).toHaveBeenCalled();
    expect(host.querySelector('.llm-reasoning-toggle')).toBe(toggle);
    expect(host.querySelector('.llm-reasoning-body').textContent).toBe(item.reasoning);
    expect(answer().textContent).toContain(note);
});
