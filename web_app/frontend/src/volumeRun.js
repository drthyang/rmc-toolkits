// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit: which 3D volumes the open run has, and how to get at their two
// files, for a folder picked in the browser and for one the server lists. No
// volume is opened to find out: names and the control file say it.
// Which files belong together: docs/algorithms/volume-fit.md.

import API_BASE_URL from './api.js';
import { VolumeFitError, controlVolumes, isVolumeName, pairVolumeFiles, readControlText, resultName } from './volumeFiles.js';

// What the server's route reads too (MAX_CONTROL_BYTES in app.py).
const MAX_CONTROL_BYTES = 1000000;

/**
 * The volumes of a run, from its control file and the names in its folder:
 * `volumes`, `{ name, fromControl }` each, and `textOnly`, the names of volumes
 * in text files, which the reader does not take. The control file decides; the
 * names in the folder count only when it names no volume (or is not there), and
 * then nothing says whether their values are logarithms.
 */
export const runVolumes = ({ control, files }) => {
    const named = [...new Set(controlVolumes(control))];
    if (named.length) {
        return {
            volumes: named.filter(isVolumeName).map((name) => ({ name, fromControl: true })),
            textOnly: named.filter((name) => !isVolumeName(name))
        };
    }
    const { pairs, textOnly } = pairVolumeFiles(files);
    return { volumes: pairs.map(({ data }) => ({ name: data, fromControl: false })), textOnly };
};

const missing = (name, where) => new VolumeFitError(
    'missing', `${name} was not found (looked in ${where}). RMCProfile writes the calculated file at a save; load the folder again after the first one.`
);

/** `{ volumes: [{ name, control, open }], textOnly, note }`, the form both kinds of folder give. */
const withFiles = ({ control, problem }, files, open) => {
    const { volumes, textOnly } = runVolumes({ control, files });
    return {
        volumes: volumes.map(({ name, fromControl }) => ({
            name,
            // Undefined: the values are linear or logarithmic, and nobody knows.
            control: fromControl ? control : undefined,
            open: (signal) => open(name, signal)
        })),
        textOnly,
        note: problem ?? null
    };
};

const folderOf = (path) => path.split('/').slice(0, -1).join('/');

/** `name` as seen from `folder`, with "." and ".." worked out; null above the top. */
const pathFrom = (folder, name) => {
    const parts = folder ? folder.split('/') : [];
    for (const part of name.split('/')) {
        if (part === '..') {
            if (!parts.length) return null;
            parts.pop();
        } else if (part && part !== '.') parts.push(part);
    }
    return parts.join('/');
};

// A disk that ignores capitals (macOS, Windows) let RMCProfile open the file
// under the name in the control file; the picker gives the name on the disk.
const folded = (path) => path.normalize('NFC').toLowerCase();

const findFile = (files, path) => {
    const exact = files.find((file) => file.path === path);
    if (exact || path === null) return exact;
    const alike = files.filter((file) => folded(file.path) === folded(path));
    return alike.length === 1 ? alike[0] : undefined;
};

/**
 * The volumes of a run opened in the browser. `current()` gives the run as it is
 * when a volume is opened: Live Data replaces its files at every save.
 */
export const pickedRunVolumes = async (run, current = () => run) => {
    const settings = run.settingsFile;
    const folder = run.structureFile ? folderOf(run.structureFile.path) : run.allFiles[0]?.path.split('/')[0] ?? '';
    const tooLarge = settings?.size > MAX_CONTROL_BYTES;
    const control = settings && !tooLarge ? await readControlText(settings.sourceFile) : undefined;
    const beside = run.allFiles.filter(({ path }) => folderOf(path) === folder).map(({ name }) => name);
    return withFiles(
        { control, problem: tooLarge ? `${settings.name} is larger than 1 MB, so it was not read.` : null },
        beside,
        async (name) => {
            const files = current().allFiles;
            const [data, calc] = [name, resultName(name)].map((each) => {
                const file = name.startsWith('/') ? undefined : findFile(files, pathFrom(folder, each));
                if (!file) throw missing(each, `“${folder || run.name}” and its subfolders, as picked`);
                return file.sourceFile;
            });
            return { data, calc };
        }
    );
};

/** The volumes of a folder on the local server, which hands over the control file and the names. */
export const serverRunVolumes = async (directory, signal) => {
    const ask = (more, stop) => fetch(`${API_BASE_URL}/api/volume?${new URLSearchParams({ dir: directory, ...more })}`, { signal: stop });
    const answer = await ask({}, signal);
    if (!answer.ok) throw new Error(`The server answered ${answer.status}`);
    const { control, files } = await answer.json();
    return withFiles({ control: control?.text ?? undefined, problem: control?.problem }, files, async (name, stop) => {
        const get = async (part) => {
            const each = part === 'data' ? name : resultName(name);
            let response;
            try {
                response = await ask({ data: name, part }, stop);
                if (response.ok) return await response.blob();
            } catch (error) {
                if (error?.name === 'AbortError') throw error;
                throw new VolumeFitError('unreadable', `${each} did not arrive whole: it may have changed meanwhile, or the server stopped. Load the folder again.`);
            }
            const sentence = await response.json().then(({ error }) => error, () => null);
            const absent = response.status === 404 && / was not found\.$/.exec(sentence ?? '');
            if (absent) throw missing(sentence.slice(0, absent.index), `the folder ${directory}`);
            if (sentence === 'Folder not found.') throw new VolumeFitError('unreadable', `The folder ${directory} was not found: it may have been moved or renamed.`);
            throw new VolumeFitError('unreadable', sentence || `The server could not hand over ${each} (${response.status}).`);
        };
        const data = await get('data');
        return { data, calc: await get('calc') };
    });
};
