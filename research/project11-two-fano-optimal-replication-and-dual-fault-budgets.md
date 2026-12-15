# Optimal replication on the two Frobenius Fano planes, in both dual ranks

Start with the [two-Fano rank and weighted-distance theorem](https://github.com/eliottcassidy2000/math/blob/247d8e277ec5294d8f10891e722c9aa8375f7786/research/project11_frobenius_degree7_two_fano_erasure_20261215.md) and the [exceptional witness census](https://github.com/eliottcassidy2000/math/blob/3e4c4170e1521b395ec5dbca7dd1f14929b5468d/research/project11_fano_degree7_exact_exceptional_witness_orbits_20261215.md). Over F_128/F_2, put w_i independently faultable physical copies at the seven phase slots i in Z/7, including zero. Let W=7q+r with 0≤r<7. For the evaluation model, distance is worst-case over rank-three or rank-four witness spaces, and over nonzero codeword differences. This does not turn a possibly wrong source witness into a source equation.

**Theorem.** The best possible distances for rank three and rank four at the same total W are
```
D3(W) = 4q + (0,0,0,1,1,2,3)[r],
D4(W) = 3q + (0,0,0,0,1,1,2)[r].
```
One common profile achieves both. Put q copies at every phase; put the extra r copies on distinct phases, choosing a progression when r=3 and the complement of a progression when r=4. Thus the optimal worst-case erasure-and-error guarantee is exactly 2e+s < D_j(W) in rank j. At W=8, for example, the distances are 4 and 3. If repeats are corrupted together, rather than being separately faultable, the formula is not the applicable metric.

## Heaviest lines and its dual

Let H(W) denote the minimum achievable heaviest weight of a line in either Fano plane. The cited theorem gives rank-three optimum W−H(W). For rank four, trace duality in that theorem identifies dependent triples in the complementary rank-three word with achievable supports of size three in rank four. No support of size at most two exists, since all pairs in rank three are independent. Every support of size at least four contains a forbidden triple, by the four-set theorem. So for every given weight vector the worst-case rank-four distance equals the *lightest* line across the same two systems, including when some weights vanish.

Averaging gives H(W)≥ceil(3W/7). Write h=H(W)−3q. A balanced vector gives h≤(0,1,2,2,3,3,3)[r]. In the r=3 case the r extra slots are a progression and no forbidden line receives all three. There are just two residues where this upper bound exceeds the ceiling. For either Fano plane define nonnegative deficits b_L=3q+h−w(L). Their total in a single plane is 7h−3r. Since three lines pass through any phase i and any two phases share one line in that plane, we have the exact inverse
```
2(w_i−q) = 3h−r − sum_(L contains i) b_L.
```
- If r=2 and h=1, one plane has total deficit one. The formula would require an odd incident deficit at all seven points, but only the three points of the marked line see it.
- If r=4 and h=2, each plane has two units of deficit. All incident deficits must be even, so both units lie on one line. The inverse then forces the same three points to be the low-weight phases in both planes. This would be a shared line, which does not exist.

This proves H(7q+r)=3q+(0,1,2,2,3,3,3)[r]. The lightest-line optimum follows by negating weights and translating by q+1 when r>0, or q when r=0. The upper bound for the heaviest line just proved by incidence applies to unrestricted integer vectors as well, so the negated profile cannot escape it by going negative. Conversely the complement of the balanced profile for 7−r gives a nonnegative balanced maximizer for the lightest line. The balanced choices in the statement simultaneously attain both.

## Census of optimum rank-three profiles

For each residue, enumerate the seven nonnegative deficits of one plane with sum 7h−3r; use the inverse and keep vectors meeting the second plane's line bound, then enforce w_i≥0. This enumeration does not grow with q. The labeled counts for r=0,1,2,3,4,5,6 are:
```
q=0 : 1, 7,  28, 21,  98, 35, 7
q=1 : 1, 7, 112, 21, 182, 42, 7
q≥2 : 1, 7, 112, 21, 189, 42, 7
```
For the dual rank-four counts, enumerate the same deficits at residue 7−r but change the cutoff instead: for r>0 retain only vectors u_i≤q+1, then send u to q+1−u. Thus an equal bank is always within one copy per phase of an exact optimum, even though the optimum need not be unique or nearly equal coordinate-by-coordinate. The incidence argument supplies the optimal distances independent of the census.

Compare [mixed-prime robust replication](https://github.com/eliottcassidy2000/abstract-structures/commit/a0e587c01e665af490088d7a03a25effe4100ddf), which controls leading cost; this calculation keeps the whole residue-class correction and the simultaneous rank-dual constraint.
