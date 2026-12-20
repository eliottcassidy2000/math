# A projective tournament that reads a signed elliptic Euler factor

The affine marked-root read is already in the archive. This note puts **all four branch points, including infinity**, on equal footing. It replaces a choice of affine chart by one named split fiber, and gives an exact second moment over the entire projective family. This is local finite-field data, not a rank proof or a verification of the linked [rank manuscript](https://www.alphaxiv.org/abs/2612.birch-and-swinnerton-dyer-rank-conjecture).

## The two K4 cuts

Let q be odd, X=P¹(F_q), and choose a nonzero homogeneous vector v_x for each x. Write A(x,y)=χ(det(v_x,v_y)), with χ(0)=0. For q≡3 mod 4 this is a tournament on q+1 vertices; for q≡1 mod 4 use the symmetric signed Paley board. For a four-element set B put

    h_B(x) = product_{b in B} A(b,x).
    R_B(t,x) = h_B(t) h_B(x),  t outside B.
    a_B(t) = -sum_{x in X} R_B(t,x).

For x distinct from t outside B, partition B arbitrarily into two pairs. For each pair read the product of the four cross-arcs from that pair to {t,x}; each read is on a named K4 and uses its K2,2 cut, not its two diagonals. Their product is R_B(t,x), independent of the partition. At t read +1 and at a branch point read 0.

Changing v_z rescales the row and column indexed by z by the same quadratic sign; every cross-cut product is invariant. A projective coordinate change contributes an additional common factor χ(det g) on each arc; it also cancels. Hence this read is invariant under all PGL₂, not just the affine maps preserving the raw orientation. It is invariant under taking the converse as well.

Take F_B(v)=product_b det(v_b,v). For any t outside B the double cover given in weighted homogeneous coordinates by w²=F_B(v)/F_B(v_t) is well defined: scaling v scales the right side by a fourth power. It is smooth of genus one (the four branch points are distinct) and has a rational point; the fiber at t is split. Each x has 1+R_B(t,x) points above it, including infinity, so a_B(t) is the Frobenius trace and its local Euler polynomial is 1−a_B(t)T+qT². For a given split-branch curve, choose a known unramified split fiber as t, or supply the sign of one unramified fiber and multiply the read by it. The unanchored branch divisor determines the pair of quadratic twists, not the sign of a nonzero trace. Changing t to u changes a_B by the factor R_B(t,u); this transition composes without correction off B. In fact R_B(t,u)R_B(u,x)=R_B(t,x). If t carries the opposite fiber sign, that transition selects the twist.

Example over F₁₁, B={0,1,3,∞}. The reads at t=2 and t=5 give −4 and +4 respectively, and the Euler polynomials are 1+4T+11T² and 1−4T+11T². The same projective tournament and branch marks serve both.

## Exact family law: an all-branch-set Gram matrix

The following elementary calculation works for any even d=2m with 2≤d≤q−1: replace the four marks by d marks, put the h_B in columns of H, one for every d-subset, and let G=HHᵀ. With D=binom(q,d) and C=(−1)^m binom((q−1)/2,m),

    G = (D−C)I + CJ.

The diagonal counts subsets avoiding one point. For x≠t, only subsets avoiding both contribute. On that punctured projective line the sign A(b,x)A(b,t) is, up to a constant, the character of det(v_b,v_x)/det(v_b,v_t). The ratio runs once over F_q* because it is a projective coordinate. Thus there are (q−1)/2 of each sign, and the off-diagonal entry is the z^d coefficient in (1−z²)^((q−1)/2).

Consequently for uniform four-sets B, signed in any manner,

    E[a_B²] = (q+1)(D+qC)/binom(q+1,4) = q − 3/(q−2).

For a **fixed** t and uniform four-sets avoiding t the mean signed trace is instead

    E[a_B(t)] = −(D+qC)/D = −1 − 3/(q−2).

The split-fiber normalization really biases the sign. The second moment stays the same with fixed t: all anchors have the same second moment by projective invariance, and summing over anchors counts each branch set exactly q−3 times. As an internal check, the second moment equals the mean absolute excess of split over nonsplit references times the corresponding sign imbalance: for a fixed B, sum_{t outside B} a_B(t) = −a_B². No Sato–Tate assertion is needed here. This is a vertical moment on split branch divisors with the specified weighting, not an average over all elliptic isomorphism classes or primes.

Exhaustive check using v_x=(x,1), v_∞=(1,0) at prime sizes:
    
    q         7       11       19        23
    sum_B a²  448     5280     91200     242880
    sum_{B avoids 0} a_B(0)
              -56     -440     -4560     -10120

Replay: for each d-subset, enumerate all x, multiply the d determinant-character signs, then add the two indicated integer sums. This also checks the example without identifying coordinate charts.

## Archive transfer

- [Lagrange's affine pencil Gram](https://github.com/eliottcassidy2000/math/blob/fb9727a96c3dc60636d24c0dfab503ec7680fcfb/research/lagrange-paley-elliptic-pencil-gram.md) uses named pencil pairs and carries an infinity correction. The homogeneous board incorporates infinity as a vertex and puts the Gram on the other axis, indexed by target/reference sites across *all* branch sets.
- [The Paley–Borel frame torsor](https://github.com/eliottcassidy2000/math/blob/fb9727a96c3dc60636d24c0dfab503ec7680fcfb/01-canon/theorems/THM-2626-paley-borel-projective-frame-torsor-and-physical-c13-boundary.md) distinguishes a projective point from its frame. Here the even K4 cuts cancel every local frame sign; the split-fiber sign is a different, arithmetic normalization.
- [The projective cap and trefoil register](https://github.com/eliottcassidy2000/math/blob/fb9727a96c3dc60636d24c0dfab503ec7680fcfb/05-knowledge/results/projective_caps_elliptic_trefoil_20261208.md) puts a named projective support on a global orientation. Here a named support also matters, but the invariant is made from two alternating cuts, not Hamiltonian-cycle packing.

What this replaces in a BSD-motivated construction is a local point-count input where the reduction has split branch locus in odd characteristic. It does not identify rational sections, a global height pairing, or rank.
