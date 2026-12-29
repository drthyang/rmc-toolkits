### Detected SG: Options, and shared sites one kind at a time

- A button **Options** on the *Detected SG* card opens a second row with **Max. tolerance** and
  **Cell repeats**. It is closed at first; a changed setting is named on the button.
- For a model with sites shared by two or more kinds (elements, or an element and listed vacancies
  `Va`) the row also gives the space group with one kind at a time: "All together", "Only Fe",
  "Only vacancies", each with the tolerance from which it holds. On a shared site that holds
  that kind only its atoms count; all other sites stay as they are, and how much of the kind sits on each site
  counts. A line uses the average position of the kind on each site, so a kind spread over two
  positions can give a lower group than a model file with only that kind.
- The headline group, its bar, the CIF and the AI Copilot use all atoms together, as before. A
  tolerance exactly on the start of a group now counts as reached.
- The Dashboard always reads every atom (up to 1 000 000) instead of a sample of 100. With 384 000
  atoms a read takes the server 2.6 s instead of 1.6 s and carries 67 MB. With Live Data and a save
  about every 5 s such a page falls behind until the saves pause; with 10 s between them each save
  is shown.
