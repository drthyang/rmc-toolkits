// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Which .rmc6f is open, and whether it is another one than before.

import { configurationSignature, fileSignature, pickStructureFile } from './browserData';

/** Whether two .rmc6f entries are the same save of the same file. */
export const isSameSave = (a, b) => Boolean(a && b) && fileSignature([a]) === fileSignature([b]);

export const SAVE_CHANGED = 'a new configuration of the run was saved';

// Without a listing, compare the answers with each other. Workers have no save.
export const matchesSave = (save, ...answers) => {
    const expected = save ?? answers.find((answer) => answer?.modelSave)?.modelSave;
    return answers.every((answer) => answer?.modelSave == null || answer.modelSave === expected);
};

// Without a listed save, the first server answer sets it for this configuration.
export const saveCheck = (save) => (answer) => {
    save ??= answer?.modelSave;
    return matchesSave(save, answer);
};

// Browser files a page could not read to the end.
const unread = new WeakSet();
export const markUnread = (file) => { if (file) unread.add(file); };

/**
 * A Live Data read of a picked folder gives new File objects for every file.
 * The model keeps the one the pages have while it is the same save, so a log
 * that grows beside it does not make them read it again; one that a page could
 * not read is replaced, which is that page's next attempt.
 */
export const withReadModel = (run, current) => {
    const read = current?.structureFile;
    return isSameSave(run.structureFile, read) && !unread.has(read.sourceFile) ? { ...run, structureFile: read } : run;
};

/**
 * The model of a server folder by its /api/files listing, or null. The server
 * decides which one it reads (parsers.find_run_configuration()); this is the
 * same rule on names and sizes. Only a file without an Atoms section, which
 * the server passes over, cannot be told from a listing.
 */
export const listedModel = (listing) => {
    const files = listing.filter((file) => file.type === 'file');
    return pickStructureFile(files, files.filter((file) => file.name.endsWith('.rmc6f') && file.size))?.path ?? null;
};

/**
 * What the pages show of a server folder: { directory, listing, saves, listed,
 * path }, the listing's signature, the saves of its .rmc6f files and the open model, by the listing (`listed`)
 * and as it counts (`path`). `read` is what the server last read, { listing,
 * path }: for this very listing it counts over `listed`, whatever the reason
 * they differ. While it is about an older listing, the path moves only with
 * `listed`, so one change is seen once.
 */
export const serverConfiguration = (known, directory, listing, read) => {
    const listed = listedModel(listing);
    const same = known.directory === directory && known.listed === listed;
    const signature = fileSignature(listing);
    const path = read?.listing === signature ? read.path : same ? known.path : listed;
    return { directory, listing: signature, saves: configurationSignature(listing), listed, path };
};
