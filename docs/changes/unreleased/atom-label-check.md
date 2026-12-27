### A warning when the atom labels do not fit the positions

- Each atom line of an `.rmc6f` says which site and which unit cell the atom belongs to, and the site
  averages, U and the space group believe it. The app now checks this when it reads a model, and warns
  when two atoms have the same site and cell, or when an atom lies more than 2 Å from the average
  position of its site (half the shortest cell edge, where that is smaller).
- The Problems section of the Dashboard, Atomic Density, PCA Ellipsoid, Displacement Directions and Bond
  Geometry pages says how many atoms and names the first or the farthest one ("Atom labels"). The
  Copilot gets the same sentences with each result that uses the labels.
- No number, file or picture changes. A model without such atoms looks as before; the Demo gives no
  warning.
- A warning does not prove a wrong label. Atoms that really moved far are reported too: very large
  thermal motion (U of 0.2 Å² and more), a site split over positions 2 Å or more apart, a freely
  turning group, or an atom that hopped.
- Found only in part: labels exchanged between two sites. Most are missed where the sites are less than
  about 2 Å apart, and all where so many atoms are exchanged that the averages move with them. A site with a
  single atom is its own average, so its distance is never reported.
