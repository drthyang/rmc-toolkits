### Detected SG can find cubic symmetry in a doubled cell

A cubic structure written with a doubled c axis could give only ≥ P4/mmm.
When the original sites agree in position and filling under every repeat translation,
the finder can now report Pm-3m (No. 221) with 48 operations. The ladder, one-kind
comparisons and Copilot use the same search. The CIF gives the selected numbered
group in its standard cell, so its cell edges and atom positions can differ from
those in an earlier export.

The standard trigonal and hexagonal axes now have equal basal edges and γ = 120°.
In a P3 example, doubling a or supplying a 60° cell used to give γ = 60° and
an unknown Wyckoff letter for Ti. Both now give γ = 120° and Ti at 1b.

At each tolerance the finder keeps a complete result from the given cell. It replaces a
lower bound only with a numbered group containing the original point group.
Adjacent equal symbols share one range. The bar shows its last operation count.
The headline and CIF use the cell at the selected tolerance.
In a noisy cell the point-group order can fall as tolerance increases.
With noisy positions a larger cell can need a looser tolerance than the usual cell before both show the same group. At 0.15 Å, 60 of 60 perovskite boxes agreed with 0.02 Å random shifts, but only 18 of 60 with 0.04 Å.
More than 384 candidate operations still give “not analysed”.
The Copilot keeps the individual sites for direction questions, sampling noise and shifts.
Averaging over a group can give the atoms a higher symmetry than the group's name, so another program can read a higher group from the CIF. This is not limited to folded cells.
If a step of the bar is narrower than the rounding of the CIF, the file can contain the next group's structure under the selected group's name.
