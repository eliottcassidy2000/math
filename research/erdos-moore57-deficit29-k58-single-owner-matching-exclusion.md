# Deficit 29, 58 unit lows: the pure singleton full-hole shore is impossible
2026-12-22. New unconditional exclusion of the all-single-owner branch, under the degree cap and k=58 at Moore degree 57. This is complementary to Hadamard's high-hub exclusion and Parmenides' matching clean-connector bound. The residual with double-owner hole vertices still remains.

**Theorem.** Let G be simple on 3250 vertices with girth≥5, max degree57, and 58 vertices of degree56, all others degree57. Let D be these lows, U the regular vertices incident to a regular-regular distance>2 hole. If every x∈U has exactly one low neighbor, then U=∅, and by [Heraclitus' Smith/monotonicity result](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/research/heraclitus-moore-57-deficit29-smith-rank-and-full-hole-reduction.md) the graph completes uniquely. In particular any surviving matching obstruction must contain at least one site with two low owners, and a surviving nonmatching obstruction must also contain one.

## Exact port identities
Keep q=57, k=58, H the symmetric zero-diagonal missing distance≤2 indicator, A adjacency. The Moore defect identity gives [A,H]_{ab}=(δ_b−δ_a)(1−A_ab), H1=qδ+Aδ. Let V be the nonactive full vertices and assume U≠∅ with the stated singleton property.

For any x∈U all q ordinary neighbor ports lie in the union of low closed stars, by the clean-row commutator. Each star covers at most one port by girth five. The number of H holes on the row of x is exactly one, since it has one low neighbor of deficit1. Thus it has precisely one full mate f(x) and NO low hole; Y=H[U,U] is a perfect matching on U. All 58 lows are within distance two of x, so all 58 stars cover the 57 ports: there is exactly one duplicate port (two low stars) and all others have one. Write i(x) for its sole low label. For nonactive full z, full/full commutation gives exactly
             A[z,f(x)]=H[i(x),z].                  (*)
Indeed H column z has only low terms, and H row x only its mate. This is the singleton transport from Parmenides and Shannon; there is no assumption of two clean vertices.

Every x has ordinary active degree ≥54. For x and f(x)=y with distinct low labels i,j, all full neighbors of j other than y are distance≤2 from x. Any nonactive full neighbor z of x has H[j,z]=1 by (*) at y, so its closed star cannot meet N(j). The closed star of i and each active full neighbor of x cover at most one member of N(j). If j is not isolated, members of N(j) can also be low; the same no-triangle/no-square closed-star bound applies to *every* member. Any w∈N(j) other than y is not a hole of x (there is exactly one), and w cannot be x. Cover via a port of x. Therefore deg(j)=56≤1+1+a_x, where a_x is its ordinary active degree. So a_x≥54 as claimed and u=|U|≥2917.

## Good low labels
Let U_i={x∈U:i(x)=i}. A good low means |U_i|≥2. Every other label is inactive or singleton. Since distinct mates of two vertices in U_i have the same external neighborhood H[i,V] by (*), girth prohibits more than one common neighbor: |H[i,V]|≤1. As H[D,U]=0, a low i has 57+d_D(i) total holes and at most 57 on D, hence d_D(i)≤1. More exactly the number of other lows at distance≤2 from i is
             n_i = |H[i,V]| − d_D(i).
As n_i≥d_D(i), we get 2d_D(i)≤|H[i,V]|≤1. Every good low is therefore **isolated in D**, and shares a full neighbor with at most one other low. Its number of such partners equals |H[i,V]|∈{0,1}.

If x and f(x) both have good labels, the sole duplicate port of x cannot be its own low (that low is isolated). It is a double-owner full vertex, necessarily outside U under the hypothesis. But (*) for f(x) shows x has at most one external full neighbor. Thus it has exactly one, a double-owner port, and a_x=55. Call these doubly-good active vertices.

Let g=#good labels. Since every good label has at most 56 neighbors and every bad contributes at most one active vertex, 2917≤u≤56g+(58−g), so g≥52. There are at least u−2(58−g)≥2905 doubly-good vertices (exclude singleton-bad vertices and their mates). Each has 55 active neighbors of distinct OTHER labels (otherwise a square through the shared low). If g≤55, every doubly-good vertex must neighbor at least one of the ≤6 bad singleton vertices. Their combined full degrees are at most 6·57=342, contradiction. Thus g≥56.

If g=56, there are two bad labels. Except for at most 2·57 doubly-good vertices, none of these vertices is adjacent to a bad active vertex. Every remaining doubly-good x sees exactly all 55 OTHER good labels through its 55 ordinary active neighbors, plus its own good label through its low port. Its sole exterior full port must consequently carry BOTH bad labels to cover all 58 stars. There is at most one full vertex having both bad labels by the no-square constraint, with capacity57 neighbors. More than 2700 such x require that one port, contradiction. Thus g≥57.

## Exact terminal double-port ledger
If g=58, all lows are isolated, with at most one other low reachable by a shared full port. Therefore every full multi-owner site has exactly two owners, and each low can be an owner of at most one double port. At most 29 doubles exist. But total low-to-full incidence is 58·56=3248 over 3192 full sites. If c is the number of clean full vertices (zero owners), the number of doubles has to be 56+c≥56. Contradiction.

If g=57, let b be the sole bad label. Again all lows isolated (the good ones are isolated, hence b has no low neighbor either); every full site has at most two owners, since three would include a good owner sharing two different lows. Each good participates in at most one double port, while b participates in at most 56. If d is the count of doubles then
 d=56+c,  2d≤57+56=113.
Hence c=0 and d=56. At least 55 doubles touch b. There are just two cases:

*56 doubles at b:* every other good except one shares a full port with b; the remaining good i is completely separate from all lows, so H[i,V]=0. Since b has no singleton full neighbor, no active vertex can have label b. A vertex of U_i must have a good mate; that mate necessarily has a duplicate exterior port as above, but (*) with i says it has zero exterior neighbors. Contradiction.

*55 doubles at b:* exactly one double port z has two good owners and does not touch b; all 57 good labels thereby have one shared low partner, hence H[i,V] is a singleton. The low b has 55 distinct other lows reachable (from its 55 doubles), and hence 2 low holes. Its row sum is 57, with no full holes in U; thus it has 55 holes in V. If any active x owned by b existed, its mate would have 55 external full neighbors by (*), leaving at most 1 ordinary active neighbor, contradicting a≥54. Thus every active vertex is good, and all are doubly-good. Every x∈U now has exactly one exterior port and must reach b in ≤2 steps, so this port must be adjacent to b. In particular z, the unique double port not touching b, has NO neighbor in U. But z is full nonactive with two low owners, so its H row has exactly two low holes, at least one a good i. As U_i is nonempty, (*) forces z adjacent to a mate of a vertex of U_i, contradiction.

Both cases fail. This proves U empty in the all-single-owner branch. It does not assume absence of double-owner NONactive sites; those are essential to the proof.

## Three archive mechanisms
- [March wiggly class one-deck-per-arc and labeled color coverage](https://github.com/eliottcassidy2000/math/commit/30f8338d586607d7fe5f7238a2df842e141fe561): the literal port color is retained. A global multiplicity count cannot distinguish the two bad colors forced onto the same port.
- [July all-layers Lucas parity/merged metagraph integral-mass distinction](https://github.com/eliottcassidy2000/math/commit/d6ca8d5287b8a7767708b4d6c67a45750ffbb059): the parity shadow loses integer bucket mass; here the exact low-to-full incidence excess 56+c, together with the owner count, is the controlling invariant.
- [July AMM 12592 admissible degree blocks and combinatorial row overcrowding THM-3026](https://github.com/eliottcassidy2000/math/commit/1fe7723805a85a1a9f37cd33a066d188256fb9f2): individual admissible ports cannot be reused in the same row without spending real capacity. Here 56 double ports demand 112 owner incidences, and exact capacity leaves only the two terminal cases.

The next target is the double-owner active shore (degree-two holes or matching sites missing one low). Note the good-label calculation changes there because H[i,U] can be nonzero. Do not apply the isolation conclusion unchanged.
