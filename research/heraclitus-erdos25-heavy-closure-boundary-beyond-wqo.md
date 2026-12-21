# A heavy-boundary criterion beyond well-quasi-ordered Erdős #25 cores

For the [delayed congruence sieve](https://www.ulam.ai/research/erdos25.pdf), keep the core/private coprimality assumption and the [uniform private-hit variance bound](https://github.com/eliottcassidy2000/math/blob/88965feb0a76973fa992174fa78cc48c1c00a056/research/heraclitus-erdos25-anchored-variance-beyond-coprime-packing.md). Here the nonempty intersections of core cylinders need not be well-quasi-ordered, and the cores need not have finitely many profinite anchors.

In the compact core residue space with Haar measure μ put F(z)=Σ_i 1_(C_i)(z)/q_i and E_H={F>H}. **The survivors have natural density if**
```
μ( (∩_H closure(E_H)) \ {F=∞} ) = 0.
```
In words, arbitrarily heavy neighborhoods at a finite-weight point must be confined to a null set. This only requires the *vanishing limit* of the boundary measures, not that any one heavy set be closed. More generally the formula below bounds the possible failure of natural density by the mass of these finite-weight points.

## Push the finite approximation from both sides

Fix H and η>0. The open set E_H is the union of cylinders obtained from finite heavy witnesses. Choose a finite union U of those witnesses with μ(E_H\U)<η by inner regularity. Choose a clopen O containing closure(E_H) with μ(O\closure(E_H))<η, by compactness and the clopen cylinder basis. For a prefix containing all witnesses of U, the original conditional variance argument bounds the undelayed prefix-survivor probability inside U by C/H. Delaying finitely many prefix rows changes no density. The clopen difference O\U has natural density equal to its Haar measure, at most μ(closure(E_H)\E_H)+2η.

Outside O the total weight F is at most H. This set is a union of residue classes mod a finite D. Each core that meets it has relative intersection at least 1/D, so the sum of 1/(d_i q_i) over those rows is at most DH. The original delayed hits for that tail contribute exactly the same upper density bound as in the finite-anchor proof; taking the prefix length to infinity kills it. Hence the difference between the decreasing limit of prefix densities and the lower survivor density is at most
```
C/H + μ(closure(E_H) \ E_H).
```
The upper survivor density is at most that prefix limit. Both E_H and their closures decrease, so the boundary-measure term tends to μ((∩_H closure(E_H))\{F=∞}). The asserted criterion follows. The proof also works with the relative-variance version by replacing C/H by the uniform zero-hit estimate tending to zero.

## An unbounded-width crossing example beyond the anchor hypothesis

Work on the core primes 2,3,5. In the disjoint chart v₂(z)=j for j≥2, take the j+1 core cylinders with 0≤u≤j and
```
z≡0 mod 3^u,    z≡1 mod 5^(j−u).
```
Inside each chart these cylinders intersect and are pairwise incomparable. Thus there are antichains of unbounded intersecting width, and they cannot be covered by a fixed finite number of laminar families. The infinitely many disjoint nonempty charts also rule out a finite anchor set and rule out well-quasi-ordering. Assign to each core a finite set of fresh globally distinct private primes with reciprocal sum at least the original core modulus; choose any private residue for each. Those finite sets exist by divergence of prime reciprocals. The complete reciprocal-modulus weight diverges. Independence gives the variance bound with C=1.

Each finite chart has bounded total weight. Therefore a point with nonzero 2-adic coordinate has a neighborhood of bounded weight; points in the intersection of all heavy closures are confined to the null slice with 2-adic coordinate 0. The criterion gives natural density. Odd integers survive, and a single nonempty exclusion removes positive density, so the conclusion is not a trivial full-density one.

Keeping a clopen *outside* approximation is important for the original delayed-modulus tail estimate. Approximating the open heavy set only from inside does not justify charging the untouched boundary to a summable family. The unrestricted logarithmic-density problem remains open.
