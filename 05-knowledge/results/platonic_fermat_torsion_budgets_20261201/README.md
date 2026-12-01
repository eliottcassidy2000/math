# The five Platonic term counts: what really transfers to Fermat and torsion

**Status (2026-12-01):** exact coefficient and height dictionary, elementary term-budget obstructions and a reusable index trade. The torsion “caps” below are predictions about limsup rank, not universal rank bounds.

## 1. The same five labels come from two different operations

Let \(V\) be the number of vertices of a Platonic solid. The five historical Pollock targets are exactly \(V+1\). On the arithmetic side, write \(a_G=1/d(G)\) for the height-count exponent of elliptic curves with exact rational torsion \(G\), as computed by [Harron–Snowden](https://arxiv.org/abs/1311.4920). The [Park–Poonen–Voight–Wood model, §8.3](https://jvoight.github.io/articles/bounded-ranks.pdf) predicts the limsup-rank threshold \(1+\lfloor24a_G\rfloor\). On the five high rows the floor is unnecessary: \(24a_G=V\) exactly.

| Solid | \(V\) | Historical \(V+1\) | Exact torsion groups on this row | \(a_G\) |
|---|---:|---:|---|---:|
| Tetrahedron | 4 | 5 | \(C_5,C_6,C_2\times C_4\) | \(1/6\) |
| Octahedron | 6 | 7 | \(C_4\) | \(1/4\) |
| Cube | 8 | 9 | \(C_3,C_2\times C_2\) | \(1/3\) |
| Icosahedron | 12 | 13 | \(C_2\) | \(1/2\) |
| Dodecahedron | 20 | 21 | trivial | \(5/6\) |

The five numbers label **eight**, not fifteen, torsion groups. The other seven are \(C_7,C_8,C_2\times C_6\) at threshold 3, and \(C_9,C_{10},C_{12},C_2\times C_8\) at threshold 2 in PPVW's convention. Thus the full multiplicities in descending threshold order are \(1,1,2,1,3,3,4\), with weighted total 91. This explains why the rough odd-threshold coding elsewhere can give a different weighted sum. A group inclusion cannot be deduced merely from the shared threshold. Nor can Platonic duality lift to a bijection on the eight matched groups: the octahedron has one group in its fiber, and its dual cube has two. That is a precise limit on the correspondence.

## 2. Fermat's polygonal theorem and Fermat primes are different links

The \(V\)-gonal sequence \(P_V(n)=n+(V-2)\binom n2\) has exact universal positive summand order \(V\): Fermat's polygonal-number theorem supplies the upper bound, and \(2V-1\) needs \(V\) summands since the first three positive values are \(1,V,3V-3\). For the corresponding Platonic sequence, a single cubic coefficient distinguishes it:
\[
 F_{V,A}(n)=P_V(n)+A\binom n3,\qquad
 (V,A)=(4,1),(6,4),(8,6),(12,15),(20,27).
\]
Indeed these are the Newton coefficients of the standard tetrahedral, octahedral, cubic, icosahedral and dodecahedral polynomials. The equality \(V=24a_G\) therefore matches the **quadratic truncation's exact additive order** to a scaled torsion height exponent; it does not control the effect of the cubic term.

The five known Fermat primes are instead \(3,5,17,257,65537\). Only 5 is both a Fermat prime and a historical Pollock target; Gauss–Wantzel also singles out 5 as the only straightedge-and-compass constructible side count among \(5,7,9,13,21\) (in particular 9 repeats 3, and 21 contains 7). This separates the actual intersection from the older [five-solids/five-primes analogy](https://github.com/eliottcassidy2000/math/commit/7abf395692b24a8fda0b9c4d099982bb894d3d91).

A less obvious exact intersection is **17**, the first integer that needs five tetrahedral numbers and also the first needing seven octahedral numbers. For example \(17=10+4+1+1+1=6+6+1+1+1+1+1\). The coin minima are checked from the available small coins, not by primality. Here are all five Fermat primes read across all five Platonic systems; an entry is the *minimum* number of nonzero summands:

| Target | Tetra. | Octa. | Cubes | Icosa. | Dodeca. |
|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 3 | 3 | 3 | 3 |
| 5 | 2 | 5 | 5 | 5 | 5 |
| 17 | 5 | 7 | 3 | 6 | 17 |
| 257 | 4 | 4 | 5 | 3 | 8 |
| 65537 | 4 | 4 | 3 | 4 | 5 |

## 3. Where the matching Pollock budgets break

Before the third positive value \(W=3V-3+A\), the only coins are \(1,V\). For \(N=qV+r\), \(0\le r<V\), the minimum length is \(q+r\): maximize the number of \(V\) coins. More generally for a budget \(V+c\) (\(c\ge0\)), the first possible failure using just these two coins is at \((c+3)V-1\): it has \(q=c+2,\ r=V-1\). Consequently there is a failure of \(V+1\) **before the third coin** exactly when
\[
 W\ge4V,\qquad\text{equivalently }A\ge V+3.
\]
Only the last two Platonic rows cross that threshold. In the icosahedral row \(W=48\), so 47 needs 14; in the dodecahedral row \(W=84\), so 79 needs 22. The three earlier rows avoid this particular mechanism. The octahedral and cubic small sharpness examples 17 and 23 use exactly \(V+1\) terms without exceeding it.

One can also solve the entire band before the fourth generator with the same short calculation. With \(a\) copies of \(W\), minimize
\[
 a+\left\lfloor\frac{N-aW}{V}\right\rfloor+((N-aW)\bmod V).
\]
For the three-coin system this is exact for every \(N\); within a fixed congruence class of \(a\) modulo \(V/\gcd(V,W)\), take the largest feasible \(a\), since the remainder is unchanged and the term count strictly decreases. For icosahedral weights \(1,12,48\) the modulus is one; the greedy mixed-radix digit sum gives precisely \(47,83,94,95,119\) above 13 below the fourth coin 124. For dodecahedral weights \(1,20,84\) it is five. Below 220, only 79 exceeds 21: below 84 this follows directly from \(q+r\); for \(84\le N<168\), trying one 84 leaves only \(143,162,163\) to check with zero 84s; for \(168\le N<220\), trying two leaves only 207 to check with one. All four alternatives are within budget. The [corrected icosahedral and dodecahedral result](https://arxiv.org/html/2608.08019v1) gives the global exact orders 15 and 22 and confirms there are no extra exceptions to the original 13 and 21. Thus the torsion matches at 13 and 21 are genuine matches to the **historical labels**, not to the proved universal additive minima. The cube bound nine is classical; the finite tests here do not assert any new global result in the tetrahedral or octahedral cases.

## 4. A term-preserving construction, and a sharp modular limit on it

The same four-slot trade works simultaneously in all five systems. Replace the indices \((t,t+2,t+2,t+2)\) by \((t+1,t+1,t+1,t+3)\), \(t\ge1\). The term count, sum of indices and sum of their squares are unchanged. The change in the polyhedral sum is exactly the third forward difference \(A\), giving the increment vector
\[
 (1,4,6,15,27).
\]
For each polygonal truncation it is zero. In particular the tetrahedral row gets an exact unit shift without changing four terms or either lower moment; applying the same trade in a different Platonic row does not give a unit shift.

More generally preserving the term count and the first moment confines any change of sum to multiples of
\[
 g=\gcd(V-2,A)\in\{1,4,6,5,9\}
\]
in the row order above. This follows from the Newton expansion. The modulus is sharp as a common divisor of all allowed changes: the two-term move \((t+1,t+1)\to(t,t+2)\) shifts \(V-2+At\), and the four-term move shifts \(A\). These shifts generate the ideal \(g\mathbb Z\); this is not a claim that an arbitrary shift can be made with a fixed small term budget. In particular a first-moment-preserving search for absolute \(+2\) outside the tetrahedral row cannot succeed. A smallest useful relaxation must change the first moment by \(2\bmod g\) for a \(+2\) target.

This is the additive analogue of the [joint move square](../chanpak_joint_move_squares_20261201/README.md): specify an actual state constraint and evaluate its exact response before composing. As a finite tournament example, a five-vertex count-9 board has single marked flips to 5 and 13, but reversing both gives 11 rather than returning to 9. The gap labels 7 and 21 still are not tournament counts; having them as octahedral and historical dodecahedral *term budgets* does not produce a bridge across those holes.

Run `node replay.js` for the exact finite sums, five-row trades, torsion grouping and example tournament square.
