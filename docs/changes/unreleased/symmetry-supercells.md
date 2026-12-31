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

A complete group is never searched again in a smaller cell.
More than 384 candidate operations still give “not analysed”.

The ladder merges repeated steps only when the group, basis, operation count
and any separate pooled fit all agree. If the pooled fit changes while the
input bound stays the same, the tooltip, Copilot and CIF identify the fit for
each interval. A change to a bound alone does not show a loss of symmetry.
CIF export stays within the selected step, even at the limit.

The Copilot counts file sites for displacement directions. In doubled SrTiO₃,
pooling oxygen selects six file sites even though the symmetry orbit has three
positions. The direction question and result include sites holding even one atom
of the chosen element. When no orbit representative contains it, the Copilot
offers matching file references directly. Selecting a single site includes every
species at that site.

Individual shifts use the groups verified on the input cell at both
tolerances, so the tool can report all ten sites against ≥ P4/mmm even
when the card folds them into five. With only a folded model available,
the shift calculation explains why it needs the original file sites.
