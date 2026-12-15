# The uncovered collar columns are a Pascal independence test

Extend the [single-column borrow law](https://github.com/eliottcassidy2000/math/blob/c81ad002742e13a0938117affe4c2bcd6511bd99/research/gilbreath-terminal-collar-single-column-borrow-and-residue-budget.md). It gives a stronger per-row count at *all* last-black residues and an aggregate bound across the shallow cone.

Use its notation: P dyadic and certified, w=P−e clipped columns, n₀=(s−e) mod P, A the distinct odd residues in the terminal word after correcting the last parity. Let L=min(w,n₀+1). All residues 0,…,L−1 must be in A. In the other columns define the holes H={u:L≤u<w, u not in A}. If L<w, the Pascal evaluation vectors
```
( binom(u,j) mod 2 )_(0≤j<L),   u in H,
```
must be linearly independent. Indeed the unit directions from borrow branches vanish on H, and the nonborrow directions come only from residues j₀≤n₀. As functions of u on this set they are exactly the degree-≤n₀ Newton impulse functions binom(u,j₀)binom(u−j₀−1,n₀−j₀) (coefficients in F₂). These form a basis of the degree-≤n₀ Newton space, because on u=0,…,n₀ they are its delta cardinal functions. So full clipped rank restricted to H forces the evaluation matrix to have rank |H|. This remains a necessary condition if the true high-phase row functions supply fewer than all available directions.

In particular |H|≤L. Thus **at least max(L,w−L) distinct corrected odd residues** are needed, often substantially more than w/2. If L is a power of two, Lucas gives the sharper positional condition that no two holes may have the same residue mod L. For general L use the [Pascal phase split](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_exact_pascal_phase_decoder_for_binary_blocks_20261214.md). The evaluation vectors repeat at the next power-of-two length M≥L, so repeated hole residues there already fail. At M=2m, L=m+t with t>0, the evaluation space consists of (u,u+v) with u free, v in the width-t space on m slots. Keep each residue with holes on both sides, and recurse on v there: individual holes may be fitted freely by u; double holes force the corresponding differences. This is an exact shape check on the proposed hole columns, not sufficiency for an actual integer collar.

## Total odd cells across the first P rows

Write K=1+(s mod P), C=P−K. For rows e≤s mod P the clipped requirements are L=K−e and w−L=C; the possible terminal correction reduces the lower count of actual odd cells by at most ε=h mod2. For higher e<P, L=w and the correction falls outside the clipped range, reducing nothing. Therefore the total number of actual odd cells in these P terminal segments is at least
```
Σ_(t=1)^K max(t,C) + C(C+1)/2 − εK.
```
For K≥C this is C²+K(K+1−2ε)/2. For K<C it is KC+C(C+1)/2−εK. Minimizing over 0≤C≤P−1 gives P²/3+O(P); the first branch is minimized at the nearest integer to (P+1/2−ε)/3, and the second branch cannot improve the minimum (it increases with C above P/2). The earlier w/2 rank benchmark alone gave P²/4+O(P).

At P=4096, with the [certified anchored prefix](https://github.com/eliottcassidy2000/math/blob/f88fb18faac5f9f026892129ed70f0a6b542eacd/research/gilbreath-collar-4096-newest-pivot-sliding-alignment.md), a sufficiently late hypothetical first failure forces at least **5,593,771** actual odd cells in those segments if its final height is even, and at least **5,591,040** if odd. The sums treat distinct residues as a lower bound on distinct cells and do not assume a random prime tape. They do not exclude a mixed collar paying that mass.
