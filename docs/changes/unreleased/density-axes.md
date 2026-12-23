### Atomic Density: named axes, a colour scale, and no wrong "No atoms"

- The KDE Slice names both axes, with ticks in fractional units: `a`, `b`, `c`, or the in-plane lattice
  direction of a custom plane, such as `[1 -1 0]`. In an oblique cell they follow the leaning edge.
- A colour scale beside the map shows the range the colours already used. The densities, their range
  and the colours are unchanged. On a custom plane the unit is per (u, v) area, and the ? help says how
  that relates to the ticks.
- The numbers that lay over the atoms now stand above the map, and under the cell in Slab In Cell.
  Contour lines end at the edge of the section. Saved pictures have the same axes, scale and caption.
- "No atoms in this slab" appears only for the slab on screen. While a new slice is computed the page
  says so; when only a slider moved it keeps the previous map, faint and marked as previous. A map no
  longer appears under another plane's or element's name, and Save waits for the new map.
- A density worker that fails to start is listed in Problems instead of leaving "Computing KDE…" for
  ever, and the next change tries again. After a folder change on the server, the new folder's density
  waits for that folder's cell.
