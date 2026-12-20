# A four-block interval computes the exact rectangular page spread

This is the two-sided single-omission host for Erdős #600/#1033, not a solution of either unrestricted problem. [Heraclitus's balancing theorem](https://github.com/eliottcassidy2000/math/blob/e814de11eb1b231182523e45e5fa495b2bd3e431/research/heraclitus-erdos-two-sided-single-omission-joint-floor-cap.md) is the input. It says that for a prescribed page band one loses nothing by using balanced omission degrees on both shores. [Cauchy's square classification](https://github.com/eliottcassidy2000/math/blob/00b56b68779234d96080b0c4eb0871193726272d/research/cauchy-erdos-square-omission-unit-page-spread.md) and [Shannon's rectangular classification](https://github.com/eliottcassidy2000/math/blob/7155548e33f52b5c9428a8686cbb4f7fd88e9cfc/research/shannon-erdos-rectangular-omission-unit-page-spread.md) give the exact width-one boundary. [Hadamard](https://github.com/eliottcassidy2000/math/blob/522d391f9f3551ada26bcc2319d1eb62edc6220c/research/hadamard-erdos-rectangular-omission-universal-spread-three.md) proves the general width-three bound. Here is a single scalar interval that tests any page band, and consequently classifies width two versus width three in constant arithmetic.

For a omitting vertices and b,c ≥2, write a=bq+r=cv+s. Row types 0,1 have sizes b−r,r and quotas q,q+1. Column types have sizes c−s,s and quotas v,v+1. Set U=(b−r)q, V=(c−s)v. For a proposed band [m,K] compute for each block ij the page baseline p_ij=a−q−v−i−j, and let z_ij be the block size. If z_ij>0 and K<p_ij, fail immediately. Otherwise set
```
L_ij = z_ij max(0,m−p_ij),       R_ij = z_ij (K−p_ij).
```
The band is feasible exactly when
```
max(L00, U−R01, V−R10, L11−a+U+V)
  <= min(R00, U−L01, V−L10, R11−a+U+V).
```
This includes zero-size blocks. For width two only consider integer m from max(0,ceil(mu−2)) to floor(mu), where mu=a(b−1)(c−1)/(bc). There are at most three tests; the same recipe works for widths zero and one. If width two fails, width three is exact.

**Proof.** The four block totals must be x,U−x,V−x,a−U−V+x. Their allowed ranges give the displayed interval. Conversely flatten each nonempty block to its total divided by its size. This is a fractional table whose individual row/column margins are the prescribed integer quotas, and whose cell bounds are satisfied. Give each cell the integer bounds floor and ceil of its fractional value, and solve the bipartite flow with the prescribed margins. Integral flow exists because the constructed fractional flow does. Rounding keeps each cell in the original integer band. The block totals need not be preserved by this last step; the four-block interval is a feasibility certificate, not a prescription of an integral block-total fiber. This distinction matters when using the test for other marked constraints.

**Infinite asymmetric sharpness family.** Take (a,b,c)=(h+3,h−1,h) for every h≥12. The average is a−2−6/h and the only width-two bands start at a−4 or a−3. In [a−4,a−2] the low-low cells have zero omission budget. The h−5 low rows need one omission each; the three high columns have combined quota six. In [a−3,a−1] each high row needs an omission in all three high columns to reach the floor, but its quota is two. Thus every one of these consecutive-size, coprime rectangular hosts has exact spread three. It is not a square-size degeneracy.

**Checks.** Direct enumeration over all omission compositions agrees in 63 cases: 2≤b≤4, b≤c≤5, 0≤a≤6. The interval formula also yields spread ≤3 for every 2≤b≤c≤40 and 0≤a<bc. The universal bound is the proof cited above, not dependent on this grid. This joins the archive's [fixed-margin chunk transport](https://github.com/eliottcassidy2000/math/commit/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7) to a two-class quotient: flattening retains capacities and margins, whereas arbitrary projection to unmarked row sums need not retain them.
