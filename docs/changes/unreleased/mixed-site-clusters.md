### Clusters follow each element on shared sites

- Cluster analysis follows individual atoms when the requested element shares a site with
  another element or a vacancy. Sharing elsewhere leaves its results unchanged. In 125 pairs
  with Zr replacing Mo in 25 pairs, it measures 100 Mo pairs and counts 25 single Mo atoms.
- A cluster can be tested when each bond occurs in at least eight cells and another cluster
  has the same member places, bonds and neighbours. A kind needs 20 such clusters. Lone clusters
  count towards the totals but cannot affect split sites, outliers or the shuffles.
- The summary counts the remaining clusters by size, always naming single atoms and atoms in
  networks. It gives the counts even when no kind can be tested. It lists up to ten kinds,
  including the kind analysed, and reports how many kinds and clusters it left out.
  A combined count that includes clusters of the analysed size says “other clusters”.
- The average-shape test now checks every matching group of at least eight clusters and
  raises the threshold when it tests several groups. When groups show distortion, the
  summary counts their clusters and identifies how many belong to the group whose edges
  and sampling error it quotes. It calls the average regular only with complete coverage
  and gives the range of average edges across all regular groups. If coverage is incomplete
  and no group shows distortion, it says how many clusters were tested or that none were.
- The empty-window message accounts for places that never hold the element together.
  A duplicate row at one place can no longer cause a division by zero or a spurious network.
- Answer checks leave untested findings open and use a shared site's results only when the
  analysed clusters account for at least half the finite clusters.
