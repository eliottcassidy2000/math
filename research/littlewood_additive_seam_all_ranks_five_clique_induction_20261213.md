# Exact additive seam and sharp next cost at every sufficiently large binary rank

Let q=2^r. Put one covector z[x] on each x in F₂^r, and count a pair xy as bad when (z[x]+z[y])·(x+y)=0. **For every r≥15** the unrestricted minimum is
```
M₀(q) = q(q/8−1)/2.
```
Every minimum mask is the union of the eight complete graphs on eight parallel affine codimension-three flats. The next distinct total is exactly **M₀(q)+3q/8**. The previously computed size 32,768 supplies the base case. No extrapolation of the signed numerical recurrence to infinity is needed.

## A five-clique bound replaces the rank-by-rank recursion

For a graph G with n vertices write c_j for its j-clique count and D_j=(j+1)c_(j+1)/c_j for the average common-neighbor count of a j-clique (when c_j>0). If T ranges over the (j−1)-cliques, counting its extensions gives sum_T d(T)=j c_j. For each j-clique S, every vertex that is not a common neighbor of S contributes to at most one d(T) for T⊂S, while each common neighbor contributes j. After summing over S and applying Cauchy–Schwarz,
```
(j c_j)²/c_(j−1) ≤ sum_T d(T)² ≤ n c_j+(j−1)(j+1)c_(j+1).
```
Consequently D_j≥[j D_(j−1)−n]/(j−1) and D_j≥jD₁−(j−1)n. If every five-clique has at most c common neighbors, this forces D₁≤(4n+c)/5. Indeed, if D₁ exceeded that threshold, the induction would give enough positive extension counts to reach the five-cliques even if their existence had not been assumed. The number of missing graph edges therefore satisfies
```
2 missing ≥ n[(n−c)/5−1].
```

Fix a direction d and let m be its number of bad pairs. Its d-fibers partition the q rows into pairs. The n=q/2−m good fibers form a graph in which adjacency means that all four cross comparisons are good. Every five-clique in this graph has at most q/32 common neighboring fibers. Here is the short address-only proof (also a special case of the [exact address projection](https://github.com/eliottcassidy2000/math/blob/4a60572592b6c4e6f64b20d80130f65c231b9325/research/additive_seam_clean_fiber_exact_address_projection_20261213.md)). Lift a row to (x,z[x]), with Q(x,z)=x·z and polar form B. Translate the five good fibers so the first representative is the zero lift. Call representatives u_0=0,u_1,…,u_4 and their pairing displacements v_0,…,v_4, whose horizontal coordinate is always d. Put w_i=v_i+v_0, for 1≤i≤4. All rows in this clique compare well, so B(u_i,w_j)=1+δ_ij; hence the four vertical w_j are independent (I+J is invertible in dimension four over F₂). A neighboring row must satisfy B(row,w_j)=1, four equations on its horizontal address. At most q/16 addresses qualify, hence at most q/32 disjoint d-fibers qualify. No assumption on the dimension or the full clean clique number is needed.

Every mixed pair of good and bad d-fibers contributes at least one bad cross comparison by the even parity of the six comparisons in the associated affine two-plane. Between two good fibers a missing graph edge contributes at least two. Adding the m internal bad pairs and applying the graph lemma gives the universal bound
```
M ≥ m(q/2+1−m)+n[(n−q/32)/5−1],    n=q/2−m.
```

## Induction including the second cost

[Erdős's finite proof](https://github.com/eliottcassidy2000/math/blob/16a8b2f0a435f19ebfb0b456dcbb91914f218460/research/erdos_additive_seam_signed_rectangle_gap_cascade_20261213.md) supplies at q=32,768 the rigid optimum and the *attained* gap 3q/8. Assume these at the preceding size q/2. If a board on q rows has **no optimal affine half**, then each of its affine halves costs at least
```
H = M₀(q/2)+3(q/2)/8 = q²/64−q/16.
```
Averaging all affine halves gives M≥2(q−1)H/(q/2−1); therefore some direction has m≥ceil(2H/(q/2−1))=q/16. For each fixed d, average the two-half cuts with normals nonzero on d. A d-edge is never internal, and every other edge is internal in exactly half of these cuts. Since both parts cost at least H, M−m≥4H. If M≤M₀(q)+3q/8, it follows that m≤q/8.

Put x=m/q. The quadratic part of the universal lower bound, divided by q², is
```
x(1/2−x)+(1/2−x)(1/2−x−1/32)/5.
```
It is concave on [1/16,1/8], with endpoints 161/2560 and 186/2560. The linear part is m−n≥−3q/8. Thus M≥161q²/2560−3q/8, which is strictly above M₀(q)+3q/8=q²/16−q/8 whenever q>640. This excludes the no-optimal-half branch through the next cost.

With an optimal affine half, the [matched-half rigidity and sharp gap](https://github.com/eliottcassidy2000/math/blob/main/research/additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md), in its arbitrary-fiber-size form used in the linked finite proof, give the claimed minimum, its mask classification, and the gap to the next cost. The pullback of a clean eight-row board attains the minimum; changing one covector in a normal direction attains the next cost as in the matched-half argument. This completes the induction.

The theorem is about binary covector comparisons and their graph masks. It does not settle a conjecture about primes or construct an absolute shtuka.
