# Four auxiliary sheets are necessary for Fermat's four-edit type chart

[Fermat's sharp 48/25 probe packet](https://github.com/eliottcassidy2000/math/blob/0827ed3508277a8df601cef4238a5e058d8cbf54/research/fermat_four_transverse_edits_girth_probe_coefficient_20261213.md) uses 25 vertex types, eight binary colors and four auxiliary sheets. The four auxiliary sheets are not an artifact of using a field: **any matching lift of the same type-and-color chart with no four-cycles needs at least four sheets**. Thus 800 rows are minimal for this specific construction template. This does not rule out a different optimal probe template on fewer rows.

Fix a∈{0,1,2}. Use the two unattached high types U=(a,0), V=(a,2), and the four attached types A_k=(k,a), k∈Z/4. For the ordered binary circuit S=(1,2,4,7), the color difference on the two-edge path U–A_k–V is
```
                     S_k + S_(k+2).
```
It is the same for all four k, because the sum of all four S vectors is zero. Consequently from any specified row of U above color x, all four paths in the lift end at a row of V above one and the same color x+S_0+S_2. Each path exists and is unique because every lifted type edge was specified to be a matching between its color fibers. The four intermediate vertices are distinct since their types A_k are distinct. If two paths end at the same V row, their union is a four-cycle. Thus the four endpoints must use four distinct auxiliary sheets. The argument does not assume translation invariance, commutativity, or even an algebraic structure on the sheets.

Fermat's F₄ shifts meet this necessary bound, and the original 800-row bank replay was rerun. The number of probes is 1,536. This is a local forced-collision witness in the type chart, not a finite rounding theorem for arbitrary powers of two.
