# The exact five-wheel test and the price of imposing it with the three-wheel

Start from the [full fold packet and ternary span minimum](https://github.com/eliottcassidy2000/math/blob/a8c7734a2eacaa279c3fd20ec6f5b80e13b23769/research/cauchy-gilbreath-saturated-fold-ternary-sieve-span.md). Up to an entrance translation the full packet is {-d,0,d}+Σ{−a_j,a_j}, where the k−1 suffix creases are strictly above the preceding radii and R_j=R_(j−1)+a_j, R₀=d. To pass the p-wheel here means to omit at least one residue, so an odd starting root class can avoid all the forbidden values. It does not make the marked sites prime.

## Exact five-wheel criterion

If 5 does not divide d, at most one suffix crease may be nonzero mod 5; if present it must be ±2d. Indeed Cauchy–Davenport rules out two nonzero creases. For one crease a, the two translated ternary blocks omit a common residue exactly when the two translates of the missing pair {−2d,2d} intersect. For a≠0 this is equivalent to 2a=±4d. If 5 divides d, any zero, one, or two nonzero creases pass. Three pass iff their three pairs {−a,a} are identical; four or more never pass. To check the only nontrivial case, with three identical pairs the sum has the four distinct values ±a,±3a. With two of one type and one of the other, scale them to two pairs {±1} and one pair {±2}; their sum fills F₅. These are the only two types of nonzero sign pairs in F₅.

## Sharp joint span at separation three

For d=3 the two wheels together require at most one crease not divisible by 3, and at most one not divisible by 5. A nonmultiple of 5 must have residue 1 or 4. Thus the allowed residues mod 15 are 0,1,4,5,6,9,10,11,14, with two one-use counters. The exact minimum span, over entrance translations and choices of root residues at 3 and 5, is
- 6 for k=1, and 14 for k=2;
- `15·2^(k−1)−26` for k≥3.

For proof, write R=15q+v, 0≤v<15. In an allowed residue t the unique cheapest strict crease is 15(q+[t≤v])+t. Larger q in the same state can never improve the output, so retain the least q for each pair of counters and residue v. Its successor has
`q'=2q+[t≤v]+[v+t≥15]` and `v'=(v+t) mod 15`.
The initial state (0,0,3) has q=0. After two updates the complete state set consists of (0,0,3) with q=3, and the following states with q=1:
`(1,1,7), (1,0,8), (0,1,9), (0,1,12), (1,0,13), (1,1,14), (1,1,2), (1,1,4)`.
For the next updates the state set is closed. In every allowed transition the tabulated source q is at least the tabulated target q, and when the two are equal the additive term in q' is at least one. This is checked directly from the nine states and allowed residues: a nonzero residue spends a counter, and among q=1 states the permitted nonzero moves are from v=8 or 13 with t=6 or 9 and from v=9 or 12 with t=5 or 10; in each case v+t≥15 or t≤v. The repeat transition t=0 attains the updating rule q↦2q+1 in each state. Hence after r≥2 updates the minimum radius is in state (1,1,2) with q=2^(r−1)−1. The schedule begins with creases 5,9, then 30,60,120,…; the span is twice the radius, as claimed. With only one update the cheapest crease is 4, giving 14.

The first joint spans beyond two folds are 34,94,214,454. Compare 32,68,140,284 on the three-wheel alone. At large depth the extra wheel changes the leading span, not just an additive endpoint count. These are local constraints on a fully saturated marked set of candidate half-gaps, not a description of the actual prime past.
