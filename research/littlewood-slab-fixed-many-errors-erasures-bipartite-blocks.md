# The local slab edge budget for arbitrary errors and erasures

Generalize the [exact six-for-five one-lie bank](https://github.com/eliottcassidy2000/math/blob/15563c61621681bf9fef19a080f53341586d5ec4/research/littlewood-hypersimplex-all-size-local-edge-one-lie-budget.md) (independently [Lagrange](https://github.com/eliottcassidy2000/math/blob/693522bacb966a04af7368e14d92b88e52e89279/research/lagrange-slab-hidden-coordinate-fixed-one-lie-all-orders.md)). These are fixed physical reads on the known coordinate atlas with unknown hidden name. A local edge tests membership in a pair of names; bank rows are edges in a multigraph, and only one copy of any pair is needed for our upper constructions. Let e replies be wrong and s more be announced erasures. Put
```
D=2e+s+1 ≥2,   l=ceil(D/2),   u=D+2−l,   L=l+u.
alpha=lu/(l+u).
```

**Result.** At fixed D the optimal budget is alpha·n+O_D(1) for n hidden coordinate names, with or without unknown global calibration. For D≠3 and n≥L the unsigned lower bound is ceil(alpha n). On multiples of L it is exact: repeat K_(l,u). With unknown calibration this same bank is exact on sufficiently large multiples. D=3 has the previously established ceil((6n−1)/5) sharpening and gives the same leading coefficient alpha=6/5.

At two lies and no erasure, D=5: the new repeating block is K_(3,4), spending **12 reads for seven names**, rather than six for five. For two lies and one erasure, D=6: K_(3,5) spends 15 reads for eight names. This complements the six-name exact calculation of [Hadamard](https://github.com/eliottcassidy2000/math/blob/cbb7aeee271661a35932712901fb813ac8dbf1a8/research/hadamard-petersen-slab-two-error-read-budgets.md). The parameter L must divide the number of names for the exact repeated-block upper assertion; the slab itself has an even number of names.

## Local incidence proof

Two columns i,j have distance d_i+d_j−2m_ij. The condition for correction with e errors and s erasures is minimum distance ≥D. A coordinate of degree l has no neighbor with degree less than u, since for neighbors d_i+d_j must be at least D+2. At most one coordinate has degree below l, since two such coordinates have distance at most 2(l−1)<D.

Write mu=2alpha. When all degrees are ≥l, a low name of degree l has deficit mu−l=l(u−l)/L against the target average degree mu. A high name of degree d≥u has surplus d−mu≥d(u−l)/L. All l stubs of each low name go to high names; their surplus pays the low deficit. Any intermediate degrees are ≥mu: there is only an intermediate degree for u=l+2, namely l+1. So the average degree is at least mu.

If D=2k and the one exceptional degree is d<k, all other names have degree at least 2k−d. For d=k−1 the total is at least (k+1)n−2, which is ≥mu n when n≥2(k+1)=L. For d≤k−2 it is at least (k+2)(n−1), likewise enough.

If D=2e+1 and d≤e−1, all other names have degree ≥e+2, so the total is at least (e+2)(n−1)≥mu n for n≥L. For d=e, its neighbors (necessarily high) require d_j≥e+1+2m_ij. Relative to their e+2 floor they contribute at least m_ij extra degree. With a low names of degree e+1 and n−1−a high names, the total degree T therefore satisfies
```
T ≥ 2(e+1)a+2e,     T ≥ (e+2)(n−1)−a+2e .
```
The first inequality counts the low stubs and the exceptional name's stubs, all matched to high names. The second uses the extra degree on neighbors of the exceptional name. Combining gives T≥mu(n−1)+2e. For e≥2, e≥alpha, yielding T≥mu n; e=1 is the already solved small exception.

## Construction and calibration

In K_(l,u), adjacent names have distance l+u−2=D, and nonadjacent names in any block have distance at least 2l≥D. That remains true across blocks. For other n, reserve one block of size between L and 2L−1 and take its complete graph: it joins names only within the block, has sufficient degrees and internal pair distances, and costs a bounded number of extra rows at fixed D. Hence the limiting slope is exact.

The signed calibration case also needs each pair distance ≤B−D, since complementing one column turns its distance d into B−d. The constructions have bounded degrees at fixed D, so that upper constraint is automatic when n is large. On multiples of L, the repeated block suffices as soon as B≥D+2u. This is a measuring-instrument ambiguity, not a globally reversing automorphism of the signed triangle register.

Checked 55,480 unsigned pair distances for 2≤D≤20 and one through four full blocks, and signed separation for three or more blocks. The inequalities above, not the replay, give the all-order assertions.

## Exact remainders for all D≥4

A balanced degree repair removes the O_D(1) overhead in the unsigned bank and, once its length B≥D+2u, in the signed bank too. This completes the departure from full blocks; compare [Hadamard's cyclic repair for pure errors](https://github.com/eliottcassidy2000/math/blob/4dfc682ca09fb50fa33a4886765df1e7fcc32681/research/hadamard-hypersimplex-pair-only-two-error-all-orders.md). For D≥4 and n≥L the unsigned optimum is exactly ceil(alpha n).

Take B=ceil(alpha n) and set x=un−2B, y=2B−ln, R=uy−lx. The low shore has x vertices, all to have degree l; the high shore has y vertices, all to have degree u. The high shore needs R internal stubs, where 0≤R≤2(L−1) is even. At n=L the original block works. For n>L, put delta=u−l∈{1,2}; the rounding bounds give x≥u−1 and y≥l·delta+1. If delta=1 then l≥3, y(y−1)≥l(l+1)≥4l≥R, and R/y<4≤u. If delta=2 then l≥2, y≥2l+1, y(y−1)≥R and R/y≤2≤u. If x=u−1, one also has R=uy−l(u−1)≥y. These inequalities guarantee that the floor and ceiling of R/y both lie between max(0,u−x) and u (when R/y is integral, they agree).

Place R/2 edges on the high shore with degrees differing by at most one. Such a simple graph exists for every edge count ≤binom(y,2): among graphs of that count, minimize squared degree sum, and move a neighbor from any vertex of degree ≥2 higher than another to the latter. Then fill each high vertex to u by giving it consecutive low neighbors in a common cyclic low list, resuming at the next unused position of that list for the next high vertex. No vertex needs more than x such neighbors, and exactly lx slots are filled, so all low vertices have degree l. Local distances are ≥D by the same shore calculation and ≤2u. This proves the claims, including the explicit sufficient signed cutoff. Checked all degree feasibility inequalities for 9,000 pairs of D and n.
