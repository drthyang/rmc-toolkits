### Detected SG: set the largest tolerance

- The *Detected SG* card has a **Max. tolerance** field, 0.05–1.5 Å (default 1 Å, as before). The ladder
  ends there, and the space group, the CIF and the AI Copilot's run context follow it. It is kept
  across pages and Live Data saves, and returns to 1 Å when another run opens.
- A smaller limit can bring a cell that was "not analysed" (too many translations) within reach. With
  a large one, towards the distance between neighbouring atoms, different sites can be taken for one
  another, or the cell is "not analysed"; the reason given now names that case. At any
  limit other than 1 Å a search with too many possible partners for each atom, which could block the
  page, is not started; the card then asks for a smaller limit. The value is kept to 0.01 Å.
- The Copilot's own `detect_symmetry` and `measure_symmetry_lowering` still search with a 1 Å limit.
