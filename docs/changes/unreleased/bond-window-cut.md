### Bond Geometry says when the window cuts a shell

- When the bond window cuts through a coordination shell, the angle card's header now says "Only
  part of the Se shell is counted" (with the pair's own element). The coordination, the angle count
  and the mean angle then miss a part of the shell; before, nothing on the page said so. Behind
  the `?`: how many neighbours the window holds, how many the whole shell holds, and where the shell
  lies in the run's partial g(r). In the Demo, Ga–Se in 2.4–3.0 Å holds 2.56 of 3.99.
- With a B–C window of its own, the line names the window that cuts. Two windows that share the shell
  between them say nothing.
- Without a partial g(r) the page goes by how unevenly the central atoms are coordinated and says
  "The window may miss part of the Se shell", for windows up to 2 Å wide.
  A rounding error no longer hides this in windows such as 1.70–2.20 Å.
- Nothing shows for a window that ends in an empty gap, nor while a new result is computed. No
  number and no default window has changed, nor what the Copilot reads.
- **It does not catch every cut.** It is silent when the window also reaches into the next shell, whose
  atoms fill the count (Ga–Se in 2.4–4.2 Å loses 1.44 of 3.99), and for a shell of few neighbours (Ga
  around Se in 2.4–3.0 Å loses 0.18 of 0.50).
