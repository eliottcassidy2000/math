# Odd-prime forced-cover hardness at named occurrence two

[Riemann's odd-prime cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/e37885e25017f673fa6a3b0e4a6f9408a6e44bd6/research/riemann-forced-cover-odd-prime-power-hardness-cutoff.md) uses a common bank of high-occurrence names. Replace that bank by individual two-row routes with score-neutral collectors. This yields the sharp occurrence-two threshold and APX-hardness at every fixed odd prime power P=p^a, a>=2, in the forced-cover model with exactly P-1 eligible names per row and universal fillers. At P=p loss is constant; at occurrence one, irrespective of capacity, the named assignment is fixed.

## Named wiring

Start with a cubic graph with m vertices (m even), minimum vertex-cover size tau, and one named unit for each of its 3m/2 edges. [Cubic minimum vertex cover is APX-hard](https://www.cs.yale.edu/homes/aspnes/pinewiki/attachments/MarkovChains/alimanti-mis-cubic.pdf). Each vertex becomes a source row. Include its three incident edge names, P-2p private names, and g=2p-4 additional individually named units. For each additional unit, create its own collector row that can take that unit and has P-2 private names. The source also can take the unit. Every row has exactly P-1 eligible names and private names force all rows. Every unit has occurrence one or two, and ordinary feasibility is guaranteed by the universal fillers after any named assignment.

A collector's vacancy from P-1 is 0 or 1, so it contributes no credit at any p-power scale, p>=3. A source receiving l nonprivate units has vacancy 2p-1-l and scale-p credit 2-ceil(l/p); higher credits vanish because 2p<p². Moving any extra name out of its source into its collector therefore cannot increase the loss, and never makes the collector worse. With every extra routed out, source l is at most three, so ceil(l/p) is exactly the indicator that the source receives a shared graph edge. Thus the optimum counts occupied source vertices in an orientation of the edge names, exactly tau.

## Budget and total loss

Take P-1 disjoint copies of the whole construction, so the total named count is divisible by P-1. Before padding the excess s=rows−names/(P-1) is (2p-5/2)m: each source provides baseline defect 2p−1, graph edge names use 3m/2 total slots per copy, and the extra named units and collector defects cancel in the total except for that baseline. Explicitly in one copy there are (g+1)m rows and m(P-2p)+3m/2+gm(P-1) distinct names; subtraction gives (2p-5/2)m after P-1 copies.

Use 2pm pad groups, each consisting of P-1 disjoint row pairs. Each pair shares one name and has P-2 private names per row. Such a group adds one to s and contributes no credit at any scale. The requirement (P/p)s at scale p now exceeds the largest total credit 2(P-1)m; no clipping can hide the objective. Higher charges are constant. Thus, by the [universal filler profile](https://github.com/eliottcassidy2000/math/blob/410c52f16efaea74463a8bd6b758b2d226a23d06/research/cauchy-wired-smith-exact-cover-load-law.md), the optimum full loss is

    ((P-1)/(p-1)) s - 2(P-1)m + (P-1)tau .

All coefficients except tau are given by the constructed board, yielding threshold NP-hardness; the integral allocation is a certificate in NP. It is an L-reduction: optimal loss is O_P(m)=O_P(tau), and from a physical allocation of loss L take the smallest occupied edge-name cover among the P-1 source copies. Its excess over tau is at most (L-OPT)/(P-1), since letting extra names enter sources can only raise the optimized scale-p deficit. For fixed P this is APX-hard. The only high-incidence legs are the universal fillers, which are not counted as names.

Together with [the binary cutoff](https://github.com/eliottcassidy2000/math/blob/d3c32dc3943253207c24927317fa4040a1d83713/research/cauchy-forced-cover-binary-capacity-hardness-threshold.md), the first hard capacity is 8 at p=2 and p² at every odd p, and the first hard occurrence is two in all those families.
