# Greedy phase-bank covering for all signed Gilbreath seams

At odd width n≥9 consider all 2(n−1) unit single-seam charts, both orientations, with one fixed positive drift s and a bank of starting wheel phases. This combines [Euler's eleven-site bank](https://github.com/eliottcassidy2000/math/commit/36a89f19d39707ce1caaaf8fc96083a926343601) and the [two-extrema interval-closure theorem](https://github.com/eliottcassidy2000/math/commit/87b527707788857fbc56b8ce24257f1c14c1fdac).

## Global optimum for a fixed drift needs no set-cover search

Every single-seam chart of width ≥9 requires s≡0 mod3. For a self-contained check it suffices to verify the unit patterns of width nine modulo 3, both starting bits and either at most one repeat or no repeat; a longer chart contains such a prefix. For s=1 or 2 mod3 the offsets always cover all residues. At s≡0 mod3 the colors occupy {0,+1} or {0,−1}, and both are used, so the allowed starting phase mod3 differs between signs. Thus one phase cannot serve both signs and the two sign optima add.

For one sign, at fixed drift test the extreme pair a,z by intersecting their starting-phase masks at every prime ≤2n−2. The block [a,z] can share a wheel phase iff all intersections are nonempty. For any one phase the covered positions form an interval by the same closure principle. Consequently the optimal bank is obtained greedily: start with the first uncovered index, extend its interval as far right as possible, then repeat. Exchange proof: any optimal cover has an interval through that index, which may be replaced by the greedy one without losing any as-yet-uncovered index that this interval covered. Induct. If a singleton does not pass, there is no bank at that drift. The monotone right-endpoint test allows binary search; no exponential subset testing is needed. CRT constructs an admissible phase for each resulting block by choosing any residue from each intersection.

## Complete Pareto frontiers, 9 through 17

Each line lists only strict improvements in phase capacity as drift grows. A larger number of phases than the first entry cannot lower the first jointly feasible drift. A single phase is impossible at unit scale.

- 9 sites: 4 phases at 15; 3 phases at 105; 2 phases at 945.
- 11 sites: 4 phases at 15; 3 phases at 1,365; 2 phases at 6,930.
- 13 sites: 5 phases at 210; 4 phases at 840; 3 phases at 6,930; 2 phases at 30,030.
- 15 sites: 6 phases at 210; 4 phases at 840; 3 phases at 30,030; 2 phases at 255,255.
- 17 sites: 6 phases at 210; 5 phases at 840; 4 phases at 945; 3 phases at 255,255; 2 phases at 4,339,335.

For example at 13 sites and drift 840 the positive blocks are [0,6],[7,11] and negative blocks [0,7],[8,11], consuming four phases total. At width 17, drift 210 permits six, 840 permits five, 945 permits four, and 255,255 permits three. Closing the second sign in one phase raises the drift to 4,339,335. This last step can be replayed by checking just multiples of 15,015: for each sign the two endpoint seams force the full two-interval criterion, whose simultaneous first multiplier is 289.

Replay for the other entries: iterate s over positive multiples of 3 through the first common two-phase case, build p-bit starting masks for the finite chart at each prime p≤2n−2, and compute the greedy number of intervals for each sign. For width 17 the sweep need only continue to the first three-phase case, since the two-phase case is the simultaneous full-seam test. The source arithmetic and exact paths here are about *local wheel admissibility*. In particular the bank does not prove common-phase prime occurrence even for every seam in a locally admissible block. Compare the verified [five-site shared-phase bank](https://github.com/eliottcassidy2000/math/commit/cdf8ccee33004de2bec59fd78dba8aeae12dd510) and [non-unit common-phase drift tradeoff](https://github.com/eliottcassidy2000/math/commit/8a1a952f6e0110eb9efb02cca47a54599fbb7ce9); they address the realization and scale axes separately.
