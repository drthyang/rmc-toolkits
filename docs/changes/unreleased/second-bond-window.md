### Copilot: bond angles between two different elements check both bonds

- `compute_bond_angles` for A–B–C with A and C different, and no B–C window given, uses the A–B window
  for both bonds, but only A–B was checked. A window that held the whole A–B shell and cut the B–C
  shell gave angles of a partial shell without a word (the Demo's Ga–Se–Ta in the whole Se–Ga shell).
  Now the Workbench asks about the B–C window and the tool refuses it, as it already did when the same
  window was given for B–C explicitly, and names the arguments to change. The result also carries the B–C
  shell reading (`shell_bc`).
- An answer confirms the whole call. So the Workbench asks about B–C only where the A–B window meets its
  own first shell; elsewhere the tool judges the call.
- As before, B–C is not checked where the run has no first shell to compare (no partial g(r)), or where
  the window lies apart from it.
