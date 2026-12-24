// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit: a run's measured 3D scattering volume beside the one RMCProfile
// fitted to it, slice by slice (docs/algorithms/volume-fit.md). App.jsx keys
// the page on the open run, so another run ends a read under way and gives the
// memory of the volume back. The volume is read when the page is first shown.

import React, { useEffect, useMemo, useState } from 'react';
import {
    Card, CardHeader, CardMeta, CardNote, Control, ControlGroup, ControlsBar, EmptyState, Hint, Page, PageIssues, Pill,
    Segmented, SegmentedButton, Switch, useIssue
} from '../ui';
import InfoBadge from '../ui/InfoBadge';
import { sampleColormap } from '../colormaps';
import { readVolumeFit } from '../volumeFit';
import { DIFFERENCE_MAP, LEFT_OUT, TOO_LARGE, VALUE_MAP, tooLargeDrawn } from '../volumeMap';
import { formatEnds, formatIndex, formatValue } from '../volumeNumbers';
import { colourLimits, firstIndex, planesOf, sliceVolume, volumePlanes } from '../volumeSlice';
import AppFooter from './AppFooter';
import VolumeMap from './VolumeMap';
import './VolumeFitPage.css';

const VIEW_LABELS = { data: 'Data', split: 'Split', calculated: 'Calculated', difference: 'Difference' };
const AXES = ['h', 'k', 'l'];
const cssColour = (rgb) => `rgb(${rgb.join(' ')})`;
// The colormaps are straight lines between anchors a quarter apart.
const gradient = (name) => `linear-gradient(90deg, ${[0, 0.25, 0.5, 0.75, 1].map((t) => cssColour(sampleColormap(name, t))).join(', ')})`;

/** Read one volume once `wanted`: `{ volume }`, `{ error }`, or neither while it is being read. */
const useVolume = (source, wanted) => {
    const [read, setRead] = useState({});
    useEffect(() => {
        if (!source || !wanted) return undefined;
        const controller = new AbortController();
        const { signal } = controller;
        source.open(signal)
            .then((files) => readVolumeFit({ ...files, control: source.control, signal }))
            .then((volume) => { if (!signal.aborted) setRead({ source, volume }); })
            .catch((error) => { if (!signal.aborted) setRead({ source, error }); });
        // The read ends, and what it gave is let go before the next one begins.
        return () => {
            controller.abort();
            setRead({});
        };
    }, [source, wanted]);
    return read.source === source ? read : {};
};

/** A number field that hands a value on only when `accept` takes it, and shows the present one otherwise. */
function LimitField({ label, value, accept, onChange }) {
    const [draft, setDraft] = useState(null);
    const number = draft === null || !draft.trim() ? NaN : Number(draft);
    const wrong = draft !== null && !(Number.isFinite(number) && accept(number));
    return (
        <Control label={label}>
            <input
                className="ui-input-compact volume-limit"
                type="text"
                inputMode="decimal"
                value={draft ?? String(value)}
                aria-label={label}
                aria-invalid={wrong || undefined}
                onChange={(event) => {
                    const next = event.target.value;
                    setDraft(next);
                    if (next.trim() && Number.isFinite(Number(next)) && accept(Number(next))) onChange(Number(next));
                }}
                onBlur={() => setDraft(null)}
            />
        </Control>
    );
}

export default function VolumeFitPage({ run, active }) {
    const { volumes, textOnly, note } = run;
    const [wanted, setWanted] = useState(active);
    if (active && !wanted) setWanted(true);
    const [choice, setChoice] = useState(0);
    const source = volumes[choice] ?? null;
    const { volume, error } = useVolume(source, wanted);
    const absent = error?.code === 'missing';
    useIssue('volume', absent ? null : error?.message, { source: source?.name });

    return (
        <Page as="div" column>
            <PageIssues />
            {volumes.length > 1 && (
                <ControlsBar>
                    <Control label="Volume">
                        <select className="ui-select" value={choice} onChange={(event) => setChoice(Number(event.target.value))} aria-label="Volume">
                            {volumes.map(({ name }, i) => <option key={name} value={i}>{name}</option>)}
                        </select>
                    </Control>
                </ControlsBar>
            )}
            {note && <Hint>{note}</Hint>}
            {!source && (
                <Hint>
                    This run&apos;s 3D data are text ({textOnly.join(', ')}), which this page does not read. When the data
                    file is HDF5 (<code>.h5</code>), RMCProfile writes its result as HDF5 too.
                </Hint>
            )}
            {absent && <Hint>{error.message}</Hint>}
            {error && !absent && <EmptyState>Nothing is shown: see the problem above.</EmptyState>}
            {source && !error && !volume && (
                <Card>
                    <div className="ui-loading" role="status" aria-busy="true">Reading the two volumes…</div>
                </Card>
            )}
            {volume && <VolumeView key={source.name} volume={volume} name={source.name} />}
            <AppFooter tight />
        </Page>
    );
}

function VolumeView({ volume, name }) {
    const { grid, logarithmic } = volume;
    const planes = useMemo(() => planesOf(grid), [grid]);
    const [view, setView] = useState('split');
    const [plane, setPlane] = useState(planes[0]);
    const [indices, setIndices] = useState(() => Object.fromEntries(planes.map((each) => [each, firstIndex(grid, each)])));
    const [takenAsLogarithms, setTakenAsLogarithms] = useState(false);
    const [log, setLog] = useState(false);
    const [showGrid, setShowGrid] = useState(true);
    // Limits typed in, by the scale they were typed on: `{ low, high }` for linear and log, `{ high }` for
    // the difference. No scale takes over a limit of another one, so the fields' own check holds: low < high.
    const [chosen, setChosen] = useState({});
    // The voxel under the pointer, `{ plane, pixel }`: a pixel's number means nothing on another plane.
    const [pointed, setPointed] = useState(null);

    const exponential = logarithmic ?? takenAsLogarithms;
    const automatic = useMemo(() => colourLimits(volume, { exponential }), [volume, exponential]);
    const logScale = log && automatic.lowPositive !== null;
    const scales = useMemo(() => {
        const own = { low: logScale ? automatic.lowPositive : automatic.low, high: automatic.high, ...chosen[logScale ? 'log' : 'linear'] };
        const difference = chosen.difference?.high ?? automatic.difference;
        return {
            values: { ...own, log: logScale },
            difference: { low: -difference, high: difference, log: false }
        };
    }, [automatic, chosen, logScale]);

    const index = indices[plane];
    const slice = useMemo(() => sliceVolume(volume, plane, index, { exponential }), [volume, plane, index, exponential]);
    const fixed = volumePlanes[plane][2];
    const last = grid.size[fixed] - 1;
    const step = (by) => setIndices((all) => ({ ...all, [plane]: Math.min(last, Math.max(0, all[plane] + by)) }));
    const place = `${AXES[fixed]} = ${formatIndex(slice.fixed.value)}`;

    const across = slice.x.values.length;
    const pixel = pointed?.plane === plane ? pointed.pixel : null;
    const point = pixel === null ? null : { ix: pixel % across, iy: Math.floor(pixel / across) };
    const choosePlane = (next) => {
        setPlane(next);
        setPointed(null);
    };
    const isDifference = view === 'difference';
    const scaleName = isDifference ? 'difference' : logScale ? 'log' : 'linear';
    const chooseLimit = (limit) => setChosen((all) => ({ ...all, [scaleName]: { ...all[scaleName], ...limit } }));
    const tooLarge = useMemo(() => tooLargeDrawn(slice, view), [slice, view]);
    const quantity = isDifference ? 'Data − calculated' : logarithmic === null && !takenAsLogarithms ? 'As stored' : 'Intensity';

    return (
        <>
            <ControlsBar>
                <ControlGroup label="View and plane">
                    <Control as="div" label="View">
                        <Segmented role="group" aria-label="View">
                            {Object.entries(VIEW_LABELS).map(([key, label]) => (
                                <SegmentedButton key={key} type="button" active={view === key} aria-pressed={view === key} onClick={() => setView(key)}>
                                    {label}
                                </SegmentedButton>
                            ))}
                        </Segmented>
                    </Control>
                    <Control as="div" label="Plane">
                        <Segmented role="group" aria-label="Plane">
                            {planes.map((each) => (
                                <SegmentedButton key={each} type="button" active={plane === each} aria-pressed={plane === each} onClick={() => choosePlane(each)}>
                                    {each}
                                </SegmentedButton>
                            ))}
                        </Segmented>
                    </Control>
                    <Switch label="HKL grid" checked={showGrid} onChange={(event) => setShowGrid(event.target.checked)} />
                </ControlGroup>
                {last > 0 && (
                    <ControlGroup label="Slice">
                        <Control as="div" className="volume-slice" label="Slice" value={`${place} r.l.u.`}>
                            <Pill size="md" onClick={() => step(-1)} disabled={index === 0} aria-label="Previous slice">‹</Pill>
                            <input
                                className="ui-range"
                                type="range" min="0" max={last} step="1"
                                value={index}
                                onChange={(event) => setIndices((all) => ({ ...all, [plane]: Number(event.target.value) }))}
                                aria-label={`Slice along ${AXES[fixed]}`}
                                aria-valuetext={`${place} r.l.u.`}
                            />
                            <Pill size="md" onClick={() => step(1)} disabled={index === last} aria-label="Next slice">›</Pill>
                        </Control>
                    </ControlGroup>
                )}
                <ControlGroup label="Colours">
                    {isDifference ? (
                        <LimitField
                            key={`difference${exponential}`} label="Colours ±" value={scales.difference.high}
                            accept={(value) => value > 0} onChange={(high) => chooseLimit({ high })}
                        />
                    ) : (
                        <>
                            <Control as="div" label="Colours">
                                <Segmented role="group" aria-label="Colour scale">
                                    <SegmentedButton type="button" active={!logScale} aria-pressed={!logScale} onClick={() => setLog(false)}>Linear</SegmentedButton>
                                    <SegmentedButton
                                        type="button" active={logScale} aria-pressed={logScale} onClick={() => setLog(true)}
                                        disabled={automatic.lowPositive === null}
                                    >
                                        Log
                                    </SegmentedButton>
                                </Segmented>
                            </Control>
                            <LimitField
                                key={`low${logScale}${exponential}`} label="From" value={scales.values.low}
                                accept={(value) => value < scales.values.high && (!logScale || value > 0)}
                                onChange={(low) => chooseLimit({ low })}
                            />
                            <LimitField
                                key={`high${logScale}${exponential}`} label="To" value={scales.values.high}
                                accept={(value) => value > scales.values.low} onChange={(high) => chooseLimit({ high })}
                            />
                        </>
                    )}
                    <Pill size="md" onClick={() => setChosen((all) => ({ ...all, [scaleName]: undefined }))} disabled={!chosen[scaleName]}>Auto</Pill>
                    {logarithmic === null && (
                        <Switch
                            label="Values are logarithms" checked={takenAsLogarithms}
                            onChange={(event) => { setTakenAsLogarithms(event.target.checked); setChosen({}); }}
                        />
                    )}
                </ControlGroup>
            </ControlsBar>
            <Card roundEnds>
                <CardHeader
                    wrap
                    title={`${VIEW_LABELS[view]} · ${plane} plane at ${place}`}
                    help={<About exponential={exponential} logarithmic={logarithmic} name={name} />}
                    meta={(
                        <CardMeta>
                            scale {formatValue(volume.scale)} · offset {formatValue(volume.offset)} ·{' '}
                            {exponential ? 'Rw of the logarithms' : 'Rw'} {volume.rw.toFixed(4)}
                        </CardMeta>
                    )}
                />
                <VolumeMap
                    slice={slice} cell={grid.cell} view={view} scales={scales} showGrid={showGrid}
                    point={point} onPoint={(at) => setPointed(at === null ? null : { plane, pixel: at })} label={`${VIEW_LABELS[view]}, ${plane} plane at ${place} r.l.u.`}
                />
                <Readout slice={slice} point={point} pixel={pixel} />
                <Legend quantity={quantity} colormap={isDifference ? DIFFERENCE_MAP : VALUE_MAP} scale={isDifference ? scales.difference : scales.values} tooLarge={tooLarge} />
                {logarithmic && (
                    <CardNote>
                        RMCProfile fitted the logarithms. The map shows intensities, so the difference here is not the one it made small.
                    </CardNote>
                )}
                {logarithmic === null && (
                    <CardNote>
                        {takenAsLogarithms
                            ? 'Linear or logarithmic: not known. Shown as intensity, exp() of the stored values, as you chose.'
                            : 'Linear or logarithmic: not known. Shown as stored.'}
                    </CardNote>
                )}
            </Card>
        </>
    );
}

/** h, k, l and the three values of the voxel under the pointer. */
function Readout({ slice, point, pixel }) {
    if (!point) return <CardNote className="volume-readout">Point at the map, or tap it, to read a voxel.</CardNote>;
    const at = { [slice.x.axis]: slice.x.values[point.ix], [slice.y.axis]: slice.y.values[point.iy], [slice.fixed.axis]: slice.fixed.value };
    const leftOut = slice.leftOut[pixel];
    return (
        <CardNote className="volume-readout" emph>
            {AXES.map((axis) => <span key={axis}>{axis} {formatIndex(at[axis])}</span>)}
            <span>data {leftOut ? 'left out of the fit' : formatValue(slice.data[pixel])}</span>
            <span>calculated {formatValue(slice.calculated[pixel])}</span>
            <span>difference {leftOut ? '—' : formatValue(slice.difference[pixel])}</span>
        </CardNote>
    );
}

function Legend({ quantity, colormap, scale, tooLarge }) {
    const [low, high] = formatEnds(scale.low, scale.high);
    return (
        <div className="ui-legend">
            <span className="ui-legend__item">
                {quantity}
                <span>{low}</span>
                <span className="volume-colourbar" style={{ background: gradient(colormap) }} />
                <span>{high}</span>
                {scale.log && <span>(log)</span>}
            </span>
            <span className="ui-legend__item">
                <span className="ui-legend__swatch" style={{ background: cssColour(LEFT_OUT) }} />
                Left out of the fit
            </span>
            {tooLarge > 0 && (
                <span className="ui-legend__item">
                    <span className="ui-legend__swatch" style={{ background: cssColour(TOO_LARGE) }} />
                    Too large to show: {tooLarge} {tooLarge === 1 ? 'voxel' : 'voxels'} of this slice
                </span>
            )}
        </div>
    );
}

const About = ({ exponential, logarithmic, name }) => (
    <InfoBadge label="About this map">
        <p>
            Measured: <code>{name}</code>. Calculated: the signal RMCProfile fitted to it, scale · calculated + offset, read
            from the file beside it. The scale, the offset and Rw are RMCProfile&apos;s own.
        </p>
        <p>
            Each voxel is one parallelogram in one colour; nothing is interpolated or smoothed. The angle and the lengths
            are those of the reciprocal axes. Values beyond the ends of the colour scale take its end colours.
        </p>
        <p>
            Grey voxels are 0 in the data file, which leaves them out of the fit. RMCProfile calculates them all the same:
            point at one to read the value.
        </p>
        {exponential && (
            <p>
                {logarithmic ? 'This run fitted natural logarithms (LOGARITHMIC). ' : ''}
                Data and fit are turned back with exp() and the difference is that of the intensities. The scale, the offset
                and Rw belong to the logarithms.
            </p>
        )}
    </InfoBadge>
);
