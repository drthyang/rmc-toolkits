### Saved figures: the legend, the run's name, and no lost figure

- A saved chart (PNG or SVG, one chart or *Save all figures*) now shows its legend: the names, colours
  and order on screen, without the hidden curves, in a strip added above the plot. Before, a saved
  Partial g(r) had six coloured curves and no names. The strip makes the file taller (26 px for one
  row); curves, axes, ranges and digits are unchanged. A name wider than the plot is shortened with "…".
- The legend entry of the ±σ band is now greyed out, and left out of the saved file, when its curve is
  hidden and no band is drawn.
- A control character in a column header no longer makes a saved SVG unreadable; it is left out.
- The run's name leads the file names of the Dashboard's charts and of the ZIP: `GTS_250K_F_Q.png`
  instead of `F_Q.png`. A file whose name does not follow RMCProfile's pattern (`box-PDF1.csv`) names no
  run: its chart gets no prefix, and neither does a ZIP that holds it, or that holds charts of several
  runs. The Bond Geometry charts and the KDE and 3D panels keep their names.
- *Save all figures* could put two figures under one name in the ZIP, and unpacking kept only one. It
  happened when a repeated title was numbered into another figure's own title: two `F(Q)` and one
  `F(Q) #2` gave `F_Q_2` twice. Every figure now has its own name, also where upper and lower case count
  as the same.
