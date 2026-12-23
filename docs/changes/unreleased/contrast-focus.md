### Legible greys, a visible keyboard focus, element symbols in their own case

- **Contrast.** Labels, table heads, quiet buttons ("Reset view", "Crystal") and the angles of the
  crystal-orientation table were a grey of 2.58 : 1 on white. Every text of every page and of the
  Copilot dock now has at least 4.5 : 1 on its own background, disabled controls aside. Changed
  tokens (light theme): `--subtle` #98a2b3 → #5c667b, `--muted` #667085 → #4f5a6f, `--success`
  #16794c → #126b43, `--warning` #b45309 → #9a4608, `--crystal` #b5842a → #8f651c. Accent text on
  an accent tint is the strong accent; loaded-file tags are mixed with the text colour; the axis
  letters a, b, c and PC1–PC3 use darker shades of their colours (the 3D axes and swatches keep
  theirs); a hidden series is struck through, no longer faded; the upper half of the symmetry
  ladder is a deeper blue.
- **Keyboard focus.** The ring was a 16% tint, and the page tabs, legend chips, the Normal menu and
  the Demo button showed none. It is now a solid blue line on every control, for the keyboard only.
- **Screen readers.** The current page tab is `aria-current`; legend chips, the symmetry ladder's
  rungs and the Bonds card's a b c button say whether they are pressed.
- **Element symbols keep their case**: Ga and "Ga–O bond", not GA and "GA–O BOND". The Bond
  Geometry tiles and the source names in the Problems section (often file names) are therefore
  shown as typed.
