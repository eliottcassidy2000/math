# Thirty-eight anchored seven-symbol coordinates are impossible

The anchored seven-symbol rainbow width is **at least 39**, even allowing repeated symbols outside the common anchor. The existing [49-coordinate construction](https://github.com/eliottcassidy2000/math/blob/3f1d59abbcf2bfdd9f20d77c0cd3add835789b9a/research/riemann-septenary-rainbow-anchored-lower-bound-unbalanced.md) supplies an upper bound. The new obstruction links the local degree-nine equality graphs through one shared target symbol; it does not require listing possible global menus.

Label each coordinate by its seven rainbow anchor symbols. On its six nonanchor sites a coordinate may repeat values. For target pair {a,b}, let w_ab be its weighted K6: the edge ij counts each coordinate with the two distinct values a and b at sites i,j. A source triple must realize all five target triples extending {a,b}, so its triangle weight is at least five. The cited pair-margin bound gives total weight ≥27. [The exact local equality census](https://github.com/eliottcassidy2000/math/blob/5d13ecf531765c115879ad0dbf305e04f5a283dd/research/septenary-anchored-rainbow-extremal-pair-graphs.md) gives degree **nine at all six sites whenever the weight is 27**. Its standalone integer replay independently gives 70 equality graphs, all regular.

Suppose there are 38 coordinates. Summing the 21 graph weights yields at most 38·15=570, whereas their minima total 567. Hence at most three target pairs have weight above 27. They touch at most six target symbols, so choose a target symbol a touched by none. For this a every graph w_ab, b≠a, is regular of degree nine. Also the total number E of equal-symbol unordered site pairs across all rows is at most three: each such pair is precisely one missing edge occurrence in the aggregate capacity 570.

At a fixed site i let f_i count rows carrying a there, let N_a be the total occurrences of a over all six sites, and let u_i count ordered collisions with a at site i (for each such row, count the other copies of a). Then

    Σ_(b≠a) deg_i(w_ab) = N_a + 4 f_i − 2 u_i.

Indeed, if the row has t copies of a and site i is not one of them, its contribution is t. If site i is one of those copies, it is 6−t, which is t+4−2(t−1). All six graphs on the left have degree nine, so the left side is 54. The site equation in particular forces N_a even. Summing it over all six sites gives

    324 = 10 N_a − 2 U_a,    U_a=Σ_i u_i ≤ 2E ≤ 6.

Thus 324≤10N_a≤336. The only multiple of ten in that range is 330, which would give N_a=33: odd. This is impossible. Therefore 38 coordinates cannot suffice.

The obstruction is an incidence constraint across the local graph dictionary, not a stronger bound on a single weighted graph. It settles neither width 39 nor the unanchored problem, and does not refer to prime-phase realization.
