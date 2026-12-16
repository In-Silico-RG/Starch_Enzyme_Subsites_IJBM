# Graphical abstract

Files: `graphical_abstract.tiff` (upload), `graphical_abstract.pdf`, `graphical_abstract.png`.
Size 13.3 × 5.32 cm (5:2), 600 dpi, 3141 × 1256 px (Elsevier minimum 1328 × 531 px); smallest text
6.1 pt at final size. Script: `code/figures/ga_v3.py`; candidate in
`figures/candidates/graphical_abstract/ga_v3.{png,pdf}`.

Three scenes, left to right, joined by block arrows, in the style measured on nine published IJBM
graphical abstracts (structure-led, short noun-phrase labels, no running prose, no title or author
list inside the image).

1. **Modified starch** — one α-D-glucose unit with R on O2, O3 and O6, depicted with RDKit through
   `fig1_protein_chem`; label "R at O2, O3, O6".
2. **The cleft** — GH13 α-amylase 1AMY with the glucose rings of every GH13 entry of the map
   superposed at subsites −3 to +3, one colour per subsite (cached ChimeraX renders, not a new
   render); label "α-amylase cleft, subsites −3 to +3".
3. **The chain** — α(1→4)-maltohexaose spanning −3 to +3, each of O2, O3 and O6 marked with a disc
   coloured by its state in the GH13 map, read from
   `resultados/analysis/45_hydroxyl_map/cell_summary.tsv` (set `all_glucoselike`); a dashed red mark
   across the cut bond between −1 and +1.

Labels over the chain: "blocked in every enzyme" bracketing −1/+1, "enzyme-dependent" bracketing the
outer subsites on each side, and "O6: the least obstructed of the three sites". A dark stamp in the
lower left reads "12 of 14 blocked cells agree with experiment". Key: same residue in every
enzyme, residue differs between enzymes, main-chain atoms only, not held.

The only numbers in the image are 1AMY and 12 of 14, both from the manuscript; every disc colour
comes from the data file.

Supersedes two rejected versions kept in `Versiones/`: a three-panel diagram of 2026-11-24
(unreadable structure render, substituents with no positional data, a legend in place of a result)
and a grid of coloured words of 2026-11-25 (no molecule, no image, a table in the slot).
