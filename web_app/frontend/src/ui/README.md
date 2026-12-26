# UI kit (`src/ui`)

The one shared look for every workspace page: a stylesheet of `ui-` classes
([`ui.css`](ui.css)) plus a handful of thin React components, built only on the
design tokens in [`../index.css`](../index.css).

- `ui.css` is imported **once**, from `main.jsx`, directly after `index.css`.
  It therefore loads before every component and page stylesheet.
- Kit `.jsx` files import **no CSS**. Import components from `src/ui`
  (`import { Card, CardHeader } from '../ui'`) or `InfoBadge` / `SaveMenu`
  from their own files.
- Page CSS **places** things; the kit **styles** them. A page may key layout
  off a kit class (`.geom-layout .ui-card { display: flex }`) or wire data to a
  kit token (`.ui-file-chip.kind-bragg { --kind-color: … }`), but never changes
  a kit class's look.

The kit was introduced as a zero-visual-change refactor (every page was moved
onto it pixel for pixel). Near-duplicate looks that existed at that point were
kept as separate variants on purpose — see [Not unified yet](#not-unified-yet).

## Inventory

### Components

| Component | Renders | Props (besides `className`, `...rest`) | Use when |
|---|---|---|---|
| `Page` | `<section class="ui-page …">` | `as`, `column`, `mobile` (default `true`), `wide`, `pbSm`, `focusAll` | the scrolling root of a workspace page |
| `Card` | `<div class="ui-card …">` | `as`, `clip`, `lift`, `roundEnds`, `pad` (`'plot'`/`'bar'`), `note` | any panel surface |
| `CardHeader` | `<h3 class="ui-card__header">` label + meta/actions | `as` (`'div'` for a non-heading bar), `wrap`, `fixed`, slots `title`, `help`, `meta`, `actions` — or `children` | the bar header of a card |
| `CardTitle` | `<h3 class="ui-card__title">` | `as` | title inside a flush header |
| `CardMeta` | `<span class="ui-card__meta">` | `fixed` | a small count / run-meta readout in a header |
| `CardNote` | `<div class="ui-card__note">` | `emph` | a note row under a card's canvas |
| `ControlsBar` | `<div class="ui-controls …">` | `as` (`'form'` when Enter in a field runs the page's action), `variant` (`'default'`/`'dense'`/`'stacked'`), `sub`, `footer` | the controls bar above a page's cards |
| `ControlGroup` | `<div class="ui-control-group" role="group">` | `label` (→ `aria-label`) | related controls that wrap as a unit |
| `Control` | `<label class="ui-control">` micro-label + widget + value | `as` (`'div'` when the row holds two interactive elements), `label`, `value`, `valueWide` | one labeled control row — inside a `ControlsBar` only |
| `Switch` | `<label class="ui-control ui-switch">` … checkbox + track | `label`, `bare`, `checked`, `onChange`, `inputProps` | a boolean option — inside a `ControlsBar` only |
| `UnitField` | `<span class="ui-unit-field">` input + unit | `unit`, `invalid`, `inputProps` (to the `<input>`, `ref` included) | a number with its unit inside the border, `[2.00 Å]` (Bond Geometry windows and bin width) |
| `Segmented` | `<div class="ui-seg ui-seg--{variant}">` | `as` (`'nav'`), `variant` (`'frame'`/`'overlay'`/`'nav'`) | a set of mutually exclusive buttons |
| `SegmentedButton` | `<button>` (adds no `type`) | `active`, `overlay`, `warm` | one segment |
| `Pill` | `<button type="button" class="ui-pill">` | `size` (`'md'`), `tint`, `active` | small pill buttons (Show/Hide, Reset zoom) |
| `ToolButton` | `<button type="button" class="ui-tool-btn">` | `axes`, `active` | card-header tools (Reset view, a b c) |
| `IconButton` | `<button type="button" class="ui-icon-btn ui-icon-btn--{variant}">` | `variant` (`'close'`/`'remove'`) | round × buttons |
| `PrimaryButton` | `<button class="ui-btn-primary">` (caller passes `type`) | `outlined`; `run` (row height, play glyph) with `busy` (spinner; caller sets `aria-busy`) and `stale` (a dot after the label) | the one primary action of a bar; `run` for a page's compute action (Bond Geometry) |
| `Chip` | `<span class="ui-chip">` | `tone` (`'success'`/`'warn'`/`'danger'`), `strong`, `center`, `truncate` | small read-only pills (Rwp, file info, window chips, the Bond Geometry *inputs changed* cue); inside a bar header (`ui-card__header`) a chip takes the header's control height (`--h-chip`, like `ElementChip`) on one line, so one appearing never grows the header |
| `ElementChip` | `<span class="ui-element-chip">` dot + text | `color` (→ `--chip`), `central` (ring) | an element in a triplet or pair, inside a `ui-element-chain` span (Bond Geometry titles) |
| `BondDash` | `<span class="ui-bond-dash">` + hidden text | `color` (→ `--bond`), `lead`, `text` (default `–`) | the bond between two element chips, or leading a chip's text in its bond-role color |
| `StatRail` | `<section class="ui-card ui-stat-rail">` title cell + `<dl>` | `heading`, `headingProps` | Model information / Detected SG |
| `Stat` | `<div class="ui-stat"><dt/><dd/></div>` | `label`, `end`, `band`, `symbol` (the label is an element symbol: its case is kept), `dtProps`, `ddProps` | one column of a stat rail |
| `StatCard` | readout tile with a status edge | `tone` (`'good'`/`'warn'`/`'bad'`), `label`, `value`, `sub` | result readouts (Auto StoG) |
| `KpiRail` | `<div class="ui-kpis"><dl class="ui-kpis__list">` | (caller adds `role`, `aria-live`, `aria-label` — they land on the wrapper, so the `<dl>` keeps its list semantics) | headline results inside a card, under its header (Bond Geometry hero) |
| `Kpi` | `<div class="ui-kpi"><dt/><dd/></div>` | `label`, `value` (none → `—`), `unit`, `sub` | one tile of a KPI rail; keeps its height before the first result |
| `Banner` | `<div class="ui-banner ui-banner--{tone}">` | `as`, `tone` (`'danger'`/`'neutral'`/`'caution'`/`'danger-light'`), `sm`, `gapLg`, `flush`, `inline`, `onDismiss` | messages above or inside a card |
| `Hint` | `<p class="ui-hint">` | | what to do next (dashed box) |
| `EmptyState` | `<div class="ui-empty">` | `fill` | nothing to show yet |
| `InfoBadge` | `?` trigger + popover (`ui-info`) | `label`, `align` (`'start'`/`'end'`: the edge it prefers; an open popover that would run off the window takes the other edge, `popoverEdge.js`), `side` (`'below'`/`'above'`: for a badge near the bottom of the page, so the open popover stays on it), `children` | a short explanation beside a label; closed, the popover takes no space (`display: none`), so a badge near the right edge never makes its page scroll sideways |
| `SaveMenu` | save trigger + format menu (`ui-save`, `ui-menu`) | `onSave`, `options`, `label`, `name` (the figure, for the Problems row), `align`, `disabled`, `busy`, `className` (`'ui-save--accent'`) | figure export; a save that throws or rejects is listed in the page's Problems section until the same save succeeds (logged outside a page) |
| `PageIssues` | `<section class="ui-issues">` rows (`ui-issue`) or nothing | `className` | the page's **Problems section**: its first child, every error and warning on the page |
| `IssueList` | the same, from a given list | `issues`, `onDismiss`, `className` | presentational core of `PageIssues` |
| `IssueStoreProvider` / `IssueScope` / `IssueWatcher` | no element while healthy | `page`, `resetKey` (scope and watcher), `onFailure`, `onRetry` (scope only) | App.jsx uses one store and a scope per page. The watcher reports uncaught errors on the visible page and clears one-off failures when the run changes. |

Every component appends `className` to its kit classes and spreads `...rest` on
its root, so `role`, `aria-*`, `title`, `style`, `data-*` and `ref` pass through.
Two exceptions take only the props listed: `InfoBadge` (no `className`, no
`...rest`) and `SaveMenu` (`className`, but no `...rest` — its root holds the
ref that closes the menu on an outside click).

`Control` and `Switch` are styled only inside a `ControlsBar`: their rules are
keyed `.ui-controls .ui-control…` (and `.ui-controls .ui-control.ui-switch…`),
so outside one the label loses its micro-label look and a `Switch` shows the
native checkbox beside its track. Making them standalone would change
specificity ties, so it waits for a visible-change pass.

### Class families (used directly where markup varies too much for a component)

| Family | Classes / variants | Use when |
|---|---|---|
| Page | `ui-page` `--column` `--mobile` `--wide` `--pb-sm` `--focus-all` | page root |
| Footer | `ui-footer` `--tight` | the app footer (content in `components/AppFooter.jsx`) |
| Card | `ui-card` `--clip` `--round-ends` `--lift` `--pad-plot` `--pad-bar` `--note` (a `--round-ends` card whose only child is its header rounds it on all four corners, no hairline: a slim note row) | surfaces |
| Bar header | `ui-card__header` `--wrap` `--fixed`; `ui-card__label`, `__actions`, `__cluster`, `__meta` (`--fixed`), `__readout` | card title bars |
| Flush header | `ui-card__header-flush` `--padded`; `ui-card__heading`, `__title`, `__source` (`__source-item`: one name in a list), `__subtitle`, `__header-actions` | chart cards whose plot continues below the title |
| Inset header | `ui-card__header-inset` (styles its `h3` and `span`) | compact plot cards (Auto StoG) |
| Card notes | `ui-card__note` (`--emph`), `ui-card__caption`, `ui-card__section` | rows and dividers inside a card |
| Legend | `ui-legend` (`--overlay`: a pill inside the canvas, bottom-left), `__item` (`.is-muted`), `__swatch`, `__note`, `__warning`, `__group`, `__subitem`, `__credit` | a color key under or inside a canvas |
| Stage | `ui-stage` `--glow` `--glow-soft` `--glow-faint` `--divided` `--orbit` | canvas / WebGL backgrounds (`--orbit` gives the grab cursor) |
| Overlays | `ui-overlay-badge` (`.is-error`), `ui-overlay-controls` `--left` `--right`, `ui-overlay-center` (a centered prompt), `ui-stage-notice` (one line and a button in place of a drawing the browser stopped), `ui-dim` (shown but not live; pair with `inert`), `ui-shimmer` (loading sweep) | status, controls and prompts over a canvas or plot |
| Table | `ui-table` `--labels` `--strong-heads` `--abbr`; `td.is-highlight`, `tr.is-dim`, `__center`, `__quiet`, `__note`, `__dot`; `ui-table-block`, `-title`, `-scroll` | dense numeric tables |
| Tag | `ui-tag` (`.is-clean`, `.is-flagged`), `__count` | a status callout row |
| Controls | `ui-controls` `--dense` `--stacked` `--sub` `--footer`; `ui-control-group`; `ui-cluster` `--grow` `--end`, `ui-cluster-label`; `ui-control`, `ui-control-label`, `ui-control-value` (`--wide`); `ui-color-dot`; `ui-role-bar` (`--role`: a bond-role bar before a label) | controls bars |
| Form widgets | `select.ui-select` (`--ring`), `select.ui-select-native`, `input.ui-input`, `input.ui-input-compact`, `ui-pair` + `input.ui-input-strong`, `ui-unit-field` (`.is-invalid`), `input.ui-unit-field__input`, `__unit`, `input.ui-range` (`--lg`), `ui-field` `--formula` `--wide` `--select` | inputs |
| Switches | `ui-switch` (`--bare`, `__track`), `ui-switch-outline` (`--button`), `ui-chip-toggle` (`.is-on`) | boolean options |
| Dropdown | `ui-dropdown`, `__button`, `__list` (`button.is-selected`) | a custom listbox |
| Buttons | `ui-btn-primary` (`--outlined`, `--run` with `.is-busy` / `.is-stale`), `ui-btn-brand` (`.is-active`), `ui-pill`, `ui-pill-tint`, `ui-pill-md` (`.is-active`), `ui-tool-btn` (`--axes`, `.is-active`), `ui-icon-btn` `--close` `--remove`; `ui-kbd` (a key hint beside an action; hidden below 1500 px so a full bar keeps one row — name the key in the action's `title` too) | actions |
| Segmented | `ui-seg` `--frame` `--overlay` `--nav`; `ui-seg__label`, `ui-seg__btn` (`--warm`, `.is-active`); frame/nav buttons take `.is-active` | exclusive choices |
| Chips | `ui-chip` `--strong` `--center` `--truncate` `--success` `--warn` `--danger`; `ui-element-chain`, `ui-element-chip` (`--central`), `__dot`; `ui-bond-dash` (`--lead`); `ui-file-chip` (`.is-hidden`), `__kind`, `__name` | read-only pills |
| Stats | `ui-stack`; `ui-stat-rail`, `__title`, `__source`, `__stats`, `__line`; `ui-stat` (`--end`, `--band`), `__sub`; `ui-stat-rail__stats.is-banded` / `.is-wrapped` (set by `StatRail`); `ui-kpis` (`__list`), `ui-kpi`, `__value` (`.is-empty`), `__unit`, `__sub`; `ui-stat-card` (`.is-good/-warn/-bad`), `__label`, `__value`, `__sub`; `ui-inline-stats`, `ui-inline-stat` (`.is-flagged`), `__null` | numbers with labels |
| Problems | `ui-issues` (`.is-error`), `__list`, `__more`; `ui-issue` `--error` `--warning`, `__mark`, `__source`, `__text`, `__count`, `__close` | the Problems section (`PageIssues`) |
| Feedback | `ui-banner` `--danger` `--neutral` `--caution` `--inline` `--danger-light` `--sm` `--gap-lg` `--flush` `--dismissible`; `ui-status` (`.is-error`); `ui-hint`; `ui-empty` (`--fill`); `ui-placeholder`; `ui-loading` `--sm` `--error`; `ui-prompt`, `__row`, `__error` (what to do next, or what went wrong, over an empty plot) | messages and empty states |
| Floating | `ui-save` (`--accent`), `__trigger`, `__icon`; `ui-menu` `--right` `--left`, `__item`; `ui-info`, `__trigger`, `__popover` `--start` `--end` `--above` | menus and popovers |
| Field bar | `ui-fieldbar` (`--readonly`), `__value`, `__ghost` | the app header's run-folder field |
| Forms | `ui-fieldset`, `__fields`; `ui-dropzone` (`.is-drag`), `__hint` | grouped parameters, uploads |
| Utility | `ui-visually-hidden`; `ui-reveal` (fade in on appearing) | hidden but accessible; a control that appears |

### The Problems section (errors are never silent)

If a page cannot render, its `IssueScope` shows a message and **Try again** in
its place. Each **Load** or change in the page's data updates its `resetKey`
and retries the failed page. On the Dashboard, **Try again** calls `onRetry`
to list the server folder again just as **Load** does. The same `RetryBoundary`
in `Issues.jsx` protects the Copilot panel.

A working page lists what is wrong on it in one compact section at its
top (`<PageIssues />`, first child of the page; App.jsx places it above the Auto
StoG page, which cannot place it itself). It renders
nothing when the page has no problem, so the layout only changes when
something is wrong. Report through the hooks in `issueStore.js`, never through
a page-level danger or caution banner:

- `useIssue(key, message, { severity, source })` — a condition (a site table
  that failed, atoms the parser skipped): listed while `message` is set.
- `useIssueSet(namespace, items)` — a list of conditions (one per plot file).
- `useReportIssue()` → `report({ message, severity, source })` — a one-off
  failure (a save): listed until dismissed, the same action succeeds
  (`useResolveIssue()`), or another run opens. `SaveMenu` does this for every
  figure save.

Errors come first, then warnings (`severity: 'warning'`). Collapsed, the
section is at most two lines tall: two problems, or the first and "N more". A card may still show its own state (a failed
chart, a 3D view's error badge, the Bond Geometry prompt) — the section is the
full list, the card points at the place.

## Tokens

All tokens live in `index.css`: the two theme blocks (surfaces, text, accent,
status, shadows, the element-chip tint `--tint-chip` and the plot area `--plot-area-opacity`, which
are stronger in dark) and one theme-invariant block (brand, ink on accent,
focus rings `--focus-ring` / `--focus-ring-danger` / `--focus-ring-inset`, extra shadows, status and plot-kind colors, chart ink, the select chevron,
radii `--radius-*`, durations `--dur-*` (`--dur-spin`, `--dur-shimmer` for the
loops), control heights `--h-*`, and the type scale `--fs-62` … `--fs-115`,
named by hundredths of a rem).

Text reads at 4.5 : 1 or better on every surface of the light theme (the one the
app sets): `--subtle`, `--muted` and `--text`, in that order, also on the accent
tint; accent text on `--accent-soft` is `--accent-strong`; a label over a 3D view or
a map sits on `--overlay-bg`. Disabled controls are fainter. Focus is a solid accent
line with a gap (`:focus-visible`; a compound field asks `:has(input:focus-visible)`).
Buttons, links, sliders and switches show it for the keyboard only, text and number
fields also after a click, as browsers do. A select takes an outline, which Safari
draws on a native one too; browsers count a clicked select as `:focus-visible`, so
`inputModality.js` marks the click (`data-input="pointer"` on `<html>`) and the rule
in `index.css` waits for a key. Where a container clips its buttons (page tabs, plot
legend, symmetry ladder, axis views, dropdown list, the Copilot's rail and Ask first
| Auto) the ring is the inset one. A rule that sets a button's own `box-shadow` at
`(0,1,1)` or higher hides the ring: give it a `:focus-visible` rule.
`__tests__/access.test.jsx` checks these rules, not the painted page.

An element symbol is never capitalized (Ga, not GA): `<Stat symbol>` keeps its
label's case, and KPI labels and problem sources, which can name elements, bonds
or files, are shown as typed.

Motion: every kit animation (`ui-shimmer`, the `--run` spinner, `ui-reveal`)
is switched off under `prefers-reduced-motion: reduce`.

Device tokens: `--viewport-h` (the visible viewport height, `100dvh` where
supported — use it for every height budget instead of `100vh`) and the
safe-area insets `--safe-top` / `--safe-right` / `--safe-bottom` /
`--safe-left` (0 except on notched / rounded screens with
`viewport-fit=cover`). On touch screens (`pointer: coarse`) the `--h-*`
control heights are larger: fields, selects and header buttons are `--h-touch`
(44px, a fingertip's target), and the kit's small buttons (tool, save, toggle,
pill, "?") keep their look but take taps on a 44px strip, an invisible
`::after` — so those classes keep `::after` free.

The root type size is fluid (15px up to a 1080p-class window, 17px at 1440p,
21px at 2160p; see `index.css`), so every rem grows on 2K / 4K monitors. Size
anything that should grow with the UI in rem — a px size stays small on a 4K
screen.

In `ui.css` every color, shadow, radius, duration, control height and font size
is a `var()`. Literals are allowed only for spacing (padding / gap / margin),
font-weight, letter-spacing, line-height, `color-mix()` percentages, relative
`em` sizes, and the geometry of a single widget (range track and thumbs, switch
knob offsets; rem where it should scale with the UI). A new value becomes a
token first.

`StatRail` is the one kit component with behaviour: it measures whether its
stats fit on one line (`statRows.js` plans the layout). When they do not, the
list takes `is-banded` if the rail marks bands (`<Stat band>`, at most two:
the runs between them are packed into rows, broken before a band start only
where needed, each row left-aligned with no leading divider) or `is-wrapped`
otherwise (an aligned grid). On a phone the stats are always a two-column
grid, a band start beginning a new row. So a rail never shows ragged wrapped
lines with stray dividers.

Media blocks in `ui.css` adapt the kit to handhelds: at ≤ 760px card headers
wrap their actions under the title and `InfoBadge` popovers open as a
full-width sheet, and on touch phones / portrait
tablets (`hover: none` and `pointer: coarse`, ≤ 1040 wide or ≤ 540 tall) the
kit's fields use 16px text, below which iOS Safari zooms the page on focus.
Where the shell scrolls (≤ 760px wide or ≤ 540px tall), `popoverEdge.js` places
an open popover between the pinned header and the Copilot's rail: under its
badge, else above it, else on the roomier side, where it scrolls. It never covers
the badge, follows it while the page scrolls, and hides while the badge is off
the screen.

## Rules

- **No page-specific look.** Page CSS may only place things — grid templates
  and areas, flex sizing, `order`, outer margins between blocks, width/height
  clamps, canvas sizing — keyed by page hook classes (`pca-layout`,
  `geom-layout`, `orient-*`, `analysis-layout`, `r-value-card`, …). It may wire
  domain data to tokens (e.g. `.ui-file-chip.kind-bragg { --kind-color: … }`).
  Borders, colors, radii, shadows, typography and control geometry come from
  the kit only, apart from the exceptions listed next.
- **Domain visualizations keep their look in their component CSS**, token-only:
  the InteractivePlot SVG marks, legend and tooltip (`InteractivePlot.css`), the
  ModelSummary tolerance ladder (`ModelSummary.css`), the OrientationView
  colorbar, axis-view panel and tooltip (`OrientationView.css`), the Volume Fit
  map's marks, half names and colour bar (`VolumeMap.css`).
- **The other look rules outside the kit** are these, and only these:
  - the app shell in `App.css`, token-only: the `.app-container` background,
    the `.app-header` bar (bottom border, background) and the brand lockup
    (`.brand-mark` radius, fill, glow and ink; `.brand-copy h1` and its `span`
    type);
  - the statistics-column dividers in `PcaKdePage.css` (`.pca-stats-col`
    `::before` hairline, and its `border-top` when stacked), token-only,
    because they are positioned from that page's grid gap;
  - the llm module's own stylesheets (`src/llm/components/*.css`; the module
    is kept extractable);
  - `FileExplorer.css` and `PlotViewer.css`, whose components nothing renders
    (not moved onto the kit).
- **State classes** (`is-active`, `is-on`, `is-hidden`, `is-error`, …) are
  always compounded with a block class, never a bare `.is-hidden {}`. In
  `ui.css` that block is a `ui-` class; outside it a state rule compounds with
  its component's own class — today `.workspace-page.is-hidden` (`App.css`),
  `.sym-brick.is-active` (the ModelSummary ladder); the llm module scopes its
  states to its own `llm-*` classes.
- **Specificity is part of the look.** `index.css` element rules interact with
  the kit, notably `button:hover:not(:disabled)` (0,2,1: panel-raised
  background + strong border) and `button:focus-visible` (0,1,1: the focus
  ring). Several looks depend on who wins those ties — e.g. `.ui-seg--nav
  button` (0,1,1) suppresses the ring because `ui.css` loads after `index.css`,
  and single-class buttons (`ui-pill`, `ui-save__trigger`, `ui-tool-btn`, …)
  still receive the global hover background. So: keep selector shapes when
  editing, and never use `@layer`, `:where()` or `!important` in `ui.css`.
  (The one `!important` in the app, `background: transparent` on the
  InteractivePlot legend's dashed swatch in `InteractivePlot.css`, predates
  the kit.)
- **Order inside `ui.css`**: blocks in catalog order (page, footer, card,
  headers, notes, legend, stage, table, tag, controls, form widgets, switches,
  dropdown, buttons, segmented, chips, stats, feedback, floating, field bar /
  forms / utilities); modifiers after their base; media queries after the
  base. One deliberate exception: `ui-table--labels` precedes the base table
  rules (its label column takes the base `muted` color).
- **`src/llm` uses kit class strings only**, never kit JS — it must stay
  extractable (see `src/llm/README.md`).

## Adding a variant

1. Reuse an existing variant if it is pixel-identical.
2. Otherwise add `ui-<block>--<name>` directly after the block's base — or a
   separate class when the base's hover/active rules would repaint it (that is
   why `ui-pill`, `ui-pill-tint` and `ui-pill-md` are three classes).
3. New values become tokens in `index.css`.
4. Add it to the inventory above, with the page that uses it.
5. Never override a kit look from page CSS.

## Adding a component

Only where markup repeats. Keep it thin: `className` appended, `...rest` spread
on the root, `as` when the element varies, slots or `children`. A component
must not add roles, aria attributes, `type` or wrapper elements that its call
sites lacked (callers that differ use the children form or the classes). Add a
case to `__tests__/markup.test.jsx`.

## Verifying a change

- `npm test` (includes the kit markup tests), `npx eslint src`, `npm run build`.
- Layout changes: load the Demo run and walk every page at the browser content
  sizes of the target devices (window chrome subtracted): iPhone 17 / 18 Pro
  402 × 874 and landscape 874 × 402, iPhone 17 / 18 Pro Max 440 × 956 and
  956 × 440, iPad Air 11" 820 × 1110, iPad Pro 11" 834 × 1210 and 1210 × 834,
  iPad Pro 13" 1032 × 1310 and 1376 × 970, a 360px phone, MacBook Air 13"
  1470 × 840, MacBook Pro 14" 1512 × 870, MacBook Pro 16" 1728 × 1000, a
  1366 × 650 laptop, 1080p 1920 × 960, 1440p 2560 × 1310 and 4K 3840 × 2030
  (emulate touch for the phones and iPads). Check that the header keeps its
  tier, no page scrolls sideways, the fill-height pages end at the footer, and
  on touch every control answers a tap 22px above, below and beside its centre
  (`document.elementFromPoint`).
- Compare computed styles before/after on every page and breakpoint (the tag +
  index path of each element → its computed style, `::before`/`::after`
  included) — a class rename with identical styling must produce an identical
  dump.
- Screenshot diffs of headless Chromium are not perfectly deterministic here: the page loads
  Inter from Google Fonts (`display=swap`), and text advances occasionally come out 1/64 px
  different between runs of the *same* build, which flips the sub-pixel phase of a few glyphs
  (≈0.06 % of a phone screenshot, a handful of glyphs). Re-shoot before chasing such a diff; a
  real CSS change reproduces.
- A second noise class does reproduce, so re-shooting alone does not rule it out: the
  anti-aliasing of a rounded corner can flip between two values depending on paint history.
  Seen on the brand mark's top corners in the header (≈6 pixels, max channel delta ≈46, e.g.
  rgb(211,223,248) vs rgb(165,190,246)) after the Live Data switch was toggled on and off; it
  persisted through a whole browser context and repeated across runs of each build, while
  geometry and computed styles were identical, and a later run of `main` rendered the other
  value. Before treating a few-pixel corner diff as a regression, shoot `main` against itself
  (A vs A′) in the same scenario — if `main` flips too, it is noise.
- Walk the states by hand (DevTools :hover / :focus-visible / :active):
  nav tabs (hover, active-tab hover, inset focus ring), pills and the save trigger
  (incl. accent), info trigger, tool buttons, overlay and frame segments,
  the dropdown trigger, legend pills (inset ring), the primary
  buttons, × buttons (incl. a hidden file chip), the Demo button in both
  states, the field bar with its input focused, the header switch (label and button
  forms), control switches, range thumbs, card lift, InfoBadge popovers.

## Not unified yet

Kept as separate variants when the kit was introduced, to change nothing on
screen; candidates for a later, visible cleanup: the micro-label sizes
(.62–.68rem, .05–.09em tracking), the five pill looks, three primary buttons,
three card-header styles, the banner looks, styled vs native selects and the
UA-styled Auto StoG export input, frame vs overlay vs nav segments, solid vs
outline switch vs chip toggle, the accent save trigger losing its tint on hover,
the active tab going transparent on hover, the dropdown chevron vanishing on
hover, the `--fs-*`
scale, chart ink that ignores the theme, and the legacy hook names (`pca-*`,
`orient-*`, `geom-*`).
