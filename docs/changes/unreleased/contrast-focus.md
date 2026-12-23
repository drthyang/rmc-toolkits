### Legible greys, a visible keyboard focus, element symbols in their own case

- **Contrast.** Labels, table heads, quiet buttons ("Reset view", "Crystal") and the angles of the
  crystal-orientation table were a grey of 2.58 : 1 on white. The text of the five pages and of the
  Copilot dock now has at least 4.5 : 1 on its background. Left out: disabled controls, which stay
  faint, the letters inside 3D views, and Auto StoG, which is hidden and was not measured. Changed
  tokens (light theme): `--subtle` #98a2b3 → #5c667b, `--muted` #667085 → #4f5a6f, `--success`
  #16794c → #126b43, `--warning` #b45309 → #9a4608, `--crystal` #b5842a → #8f651c. Accent text on
  an accent tint is the strong accent; loaded-file tags are mixed with the text colour; labels over
  a 3D view or a map have a less transparent ground; field hints (placeholders) are the same grey
  in every browser; the axis names a, b, c and PC1–PC3 use darker shades of their colours (the 3D
  axes and swatches keep theirs) and keep a light plate while their view is hovered; a hidden
  series is struck through, no longer faded; the upper half of the symmetry ladder is a deeper blue.
- **Keyboard focus.** The ring was a 16% tint, and the page tabs, legend chips, the Normal menu and
  the Demo button showed none. The controls of the pages and of the dock now show a solid blue line.
  Buttons, links, menus, sliders and switches show it for the keyboard only; text and number fields
  also show it after a click, as browsers do. On a phone, a control reached with Tab or Shift+Tab
  stops clear of the pinned header, and a page tab half out of view scrolls in.
- **Screen readers.** The current page tab is `aria-current`; legend chips (the ±σ band's too), the
  symmetry ladder's rungs and the Bonds card's a b c button say whether they are pressed.
- **Element symbols keep their case**: Ga and "Ga–O bond", not GA and "GA–O BOND". The Bond
  Geometry tiles and the source names in the Problems section (often file names) are therefore
  shown as typed.
