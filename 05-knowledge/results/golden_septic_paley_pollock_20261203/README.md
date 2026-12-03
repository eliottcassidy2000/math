# The golden septic: a Paley port, Mazur torsion, and seven octahedral slots

December 3, 2026. Continues [the golden quintic](../golden_colors_quintic_euler_20261203/README.md) and [the seven-slot rational cancellation theorem](../pollock_graph_cancellation_and_billion_seed_20261203/README.md). Explicit algebra, modular checks, and positive seven-term arithmetic strips; no universal Pollock or GRH claim.

## 1. Two septic levels and one F42 action

Put phi=(1+sqrt(5))/2 and u=phi², so Tr(u)=3 and Tr(u²)=7. Let D_7(X)=X^7−7X^5+14X³−7X. The identity D_7(v+v^−1)=v^7+v^−7 follows by recurrence for the latter sum. If v^7=u and zeta is a primitive seventh root of unity, the roots of D_7(X)−3 are x_j=v zeta^j+v^−1 zeta^−j, j mod 7. The map y_j=x_j²−2 gives the roots of D_7(Y)−7. Its inverse is x_j=3/(y_j³−y_j²−2y_j+1) by the defining equation. D_7(3)=843, so the first polynomial shifted by X->X+3 is Eisenstein at 7 (constant term 840). The second is directly 7-Eisenstein.

The ambient field A=Q(zeta,sqrt(5),v) has degree 84: its degree is at most 84 and divisible by 7 and 12 by irreducibility and disjointness of Q(sqrt(5)) from Q(zeta). Its automorphisms take zeta to zeta^a, u to u^epsilon and v to zeta^b v^epsilon. The root permutation is j->epsilon(aj+b), and these permutations give every element of AGL(1,7) of order 42. The order-two kernel is the simultaneous inversion of zeta and u,v. Thus the two septics have the same splitting field L with affine group C7 semidirect C6. The translation-fixed sextic field B=Q(zeta+zeta^−1,sqrt(−35)): both generators are fixed by the ambient kernel, and their compositum has degree six.

For p≠5,7 the multiplier is a=p(p/5) mod 7. If a has order 2,3,6 then its root-cycle type is 1,2,2,2; 1,3,3; or 1,6 respectively. If a=1, the type is 1^7 or 7. For the split test put epsilon=(p/5), k=(p−epsilon)/7. Frobenius acts trivially on all sheets iff u is a seventh power in the cyclic group of order p−epsilon: F_p^* for epsilon=+1, the norm-one subgroup of F_(p²)^* for epsilon=−1. Indeed in the first case choose v with v^p=v; in the second choose v with v^p=v^−1, which cancels Frobenius on the sheets as p=-1 mod 7. Both are equivalent to u^k=1. Since k is even and the two roots of phi's polynomial are phi and −1/phi, the Binet formula reduces this to F_k=0 mod p. The direct exact residue checker covers all 667 good primes below 5000. The first fully split prime is 307 and is of the epsilon=−1 kind; the first epsilon=+1 split prime is 2269. The five type counts are 14,96,114,216,227 in the order identity, translation, order 2, order 3, order 6.

### Conductor and local factors

For E=Q(x_0) the signed discriminant is −5³7⁷. The derivative of D_7 has six distinct critical points and critical values ±2, three times each (put X=z+z^−1 and use z^14=1 with z≠±1). Thus the polynomial discriminant is −7⁷(t²−4)³ for D_7−t. At 7 a shifted Eisenstein root generates the local integer ring. At 5 the auxiliary Kummer step is unramified over Q(zeta,sqrt(5)) since v is a unit and the residue characteristic isn't 7. The inertia reflection has three 2-cycles and one fixed point, so its tame discriminant exponent at 5 is three, matching the polynomial exponent. Elsewhere there is no discriminant. For the companion polynomial t=7 the field is unchanged and the integral index is 27.

The augmentation representation on the seven sheets is induced from any nontrivial character of Gal(L/B)=C7. Its dimension is six and its L-function is zeta_E/zeta_Q, a finite-order Hecke L-function over B by class field theory. The abelian sextic B has two characters of conductor 7 and three of conductor 35, hence |disc B|=5³7⁵. Conductor induction yields relative conductor norm 7², and the unique prime above 7 is totally ramified of degree six with norm 7. Thus the Hecke conductor is its square. At 7 inertia is transitive on the roots by Eisenstein and the augmentation local factor is 1. At 5 the invariant permutation coordinates are the singleton and three reflection pairs; Frobenius has order three on the pairs (5 mod ±1 in F7^*), so the local denominator after removing the invariant constant is 1−z³. For a good prime the denominator is product(1−z^ell)/(1−z) over its cycle lengths; the logarithmic coefficient is #Fix(g^r)−1. These are exact arithmetic inputs, not estimates.

## 2. Paley's two phases and the three reflected pairs

On F7 put i→j when j−i is in {1,2,4}. A multiplier in the squares preserves the Paley tournament, and a nonsquare takes its converse. The unordered pairs {±1},{±2},{±3} give a second readout: the multiplier modulo ±1 permutes them by a 3-cycle, its inverse, or identity. Together the Paley bit and the pair turn identify the multiplier, because −1 is nonsquare. A marked sheet and its image then recover the translation. Thus the seven-sheet version does not inherit the quintic's four orientation phases, and neither unmarked Paley phase alone detects a translation.

For every c in F7 the reflection j->2c−j gives a chart of one singleton and three matched pairs. Conjugation by an affine map sends the chart at c to the chart at g(c). Hence the logarithmic Euler coefficient #Fix(g^r)−1 is also the number of these *arithmetic* reflection charts preserved by g^r, minus one. Nontrivial translations preserve none. Nonidentity multipliers preserve exactly one. The identity preserves all seven.

The seven arithmetic charts sit in the full set of 105 rational matching charts from the Pollock classification. At a fixed singleton there are 15 perfect matchings on the other six vertices, and scalar multiplication acts as rotation of a six-cycle. In powers 0, ±1, ±2, and 3 of that rotation the fixed counts are 15,1,3,7: the full rotation fixes just the antipodal matching; the order-three rotation pairs the two odd orbits by an equivariant bijection; the half-turn allows the antipodal matching or crossing any chosen two opposite pairs in either of two ways. Thus orbit sizes at a fixed singleton are 1,2,3,3,6. Allow translations and they become **7,14,21,21,42**, verified with all labelled charts. The repeated 21 here is an actual orbit size, not a Hamiltonian path count.

There is a canonical geometry behind the fixed-singleton fifteen: take the even-weight subspace of F2^6 modulo the all-ones word. It is a four-dimensional binary symplectic space. Its 15 nonzero elements have unique weight-two representatives, and each perfect matching yields an isotropic plane: the three weight-two pairs sum to the all-ones word and are pairwise orthogonal. Conversely a maximal isotropic plane gives three disjoint pairs. These are 15 Lagrangian planes, not Mazur's 15 torsion groups. In particular the coordinate permutation group acts transitively on these planes; it does not naturally act that way on the abstract rational torsion types.

## 3. A literal 7-isogeny link, with a boundary

For E0: y²−xy−4y=x³−4x², the point P=(0,0) has order 7: 2P=(4,8), 3P=(2,2), and 4P=(2,4)=−3P by the chord-and-tangent formula. Its discriminant is −2^7·13. By Mazur the rational torsion here is C7. The isogeny with kernel generated by P has dual kernel mu_7 (by the isogeny pairing). Twisting by 5 makes that dual kernel have Galois character omega_7 times (·/5), exactly the multiplier in the septic. Any division fiber of this twisted dual isogeny over a rational point is therefore an affine F7-torsor with the same linear phase. This does not identify its translation class with the golden septic, which is directly a seventh-root fiber of a norm-one torus. Establishing that specific elliptic realization would require testing the Kummer image.

The [Harron–Snowden](https://arxiv.org/abs/1311.4920) height exponents and [PPVW §8.3](https://jvoight.github.io/articles/bounded-ranks.pdf) use a different register. The historical Pollock labels and heuristic rank thresholds coincide here:

| Label / solid | Rational torsion rows on that threshold |
|---|---|
| 5 tetrahedron | C5, C6, C2×C4 |
| 7 octahedron | C4 |
| 9 cube | C3, C2×C2 |
| 13 icosahedron | C2 |
| 21 dodecahedron | trivial |

These are eight rows. Three rows are at 3 and four at 2 in PPVW's convention; C7 belongs to the 3 group, not threshold 7. The thresholds concern the predicted finiteness of ranks above a level, not universal caps, and later constructions challenge some original rows. The historical Pollock budgets are likewise not all valid universal bounds. The numeric (13,9,9) match with two distinct nine-tiling nodes and the 13-node in the five-site metagraph is a comparison of readouts, not a torsion functor. See the [torsion-threshold audit](../torsion_thresholds_square_sum_20261129/README.md) and [Platonic budget audit](../platonic_fermat_torsion_budgets_20261201/README.md). The affine Paley and isogeny characters above are actual maps.

## 4. Seven positive octahedral slots with no three-square hole

Let O(n)=(2n³+n)/3 and T(n)=n(n+1)/2. Equal integer-centered pairs give 2O(c)+4c x², so three pairs and a singleton require a sum of three squares. Instead fix an odd common pair sum s and put
    D(s)=(s³+5s)/6.
Then
    O((s−1)/2−x)+O((s+1)/2+x)=D(s)+4s T(x).
By the three triangular number theorem, for every singleton r>=1 and every integer 0<=R<=T((s−3)/2), the number O(r)+3D(s)+4sR is a sum of exactly seven positive octahedral terms. Indeed each of three nonnegative triangular indices is at most (s−3)/2 because its value is at most R, so all six paired indices are positive. This is the half-integer-center counterpart of the integer-center matching chart. The common residue condition is still real: removing the three-square obstruction does not select s,r for an arbitrary N.

For s=7^k with k>=1, the image of O modulo s is exactly the lifts of {0,±1,±2} modulo 7, since these and only these values occur mod 7 and every attained class has a regular preimage. O(x)=x mod 4. Also 3D(s)=3s mod 4s. Thus the available residues N mod 4s in this construction are **exactly 20·7^(k−1)**, with the only forbidden mod-7 classes ±3. For each allowed residue choose a positive port r<=4s by Hensel and CRT, and it gives all points in its normalized triangular strip of length T((s−3)/2)+1. This yields explicit long strips in both parities while explaining precisely why this family alone is not a universal seven-term construction. Example s=49,r=9,R=111 gives 81192 with indices (9,10,39,21,28,24,25), via 111=T(14)+T(3)+T(0). The residual 111 is forbidden for three squares but not three triangular numbers. This is a different center from the old integer-center repair, not a representation of all heights.

There is also a literal degree-21 composition: for parameter a use D_n(z+a/z,a)=z^n+(a/z)^n. Since D_3(x,−1/6)=3O(x)/2,
    D_7(3O(x)/2, (−1/6)^3) = D_21(x,−1/6).
This relates the degrees 3,7,21, not their additive summand budgets. [Brady](https://arxiv.org/abs/1509.04316) supplies the global eventual seven-term theorem; the direct strips here do not replace its unresolved small-to-large handoff.

Run node check.js for residue, chart, and arithmetic identity checks.
