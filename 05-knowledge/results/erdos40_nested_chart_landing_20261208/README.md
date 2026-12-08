# Erdős #40: changing finite-field readings without moving the old integers

This follows the [mixed Jacobian shear](../erdos40_jacobian_mixed_shear_20261208/README.md). We can now change the reading at every scale with literal prefix preservation. A general doubling lemma explains why one compatible Sidon chart alone cannot carry enough density; a fixed number of independent charts partly fills the gap. This is a constructive model, not a solution to [Erdős #40](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/40.lean) or an improvement to [Pliego's general growth bounds](https://arxiv.org/abs/2405.04154).

## 1. A full nested chart must at least double its dimension

Let V,W be vector spaces of equal finite dimension over F_p. Call a map f:V->W planar when, for each nonzero u, D_u f(x)=f(x+u)-f(x) is a bijection V->W; equivalently its graph is Sidon. Indeed repeated equal ordered differences of distinct graph points are equivalent to two different unordered representations of a sum. For context on the classical terminology see [Schmidt and Zhou](https://math.uni-paderborn.de/fileadmin-eim/mathematik/AG-Diskrete_Mathematik/Publications-schmidt/planar.pdf).

Suppose E⊂V and F⊂W are d-dimensional subspaces, d>=1, with f(E)⊂F. For u∈E nonzero, D_u f maps E bijectively onto F (it maps into F and is injective). No point outside E can have its D_u value in F. Consequently on each nonzero coset y+E the map

    x in E -> f(y+x) modulo F

is injective: a repetition contradicts the preceding derivative property with u the difference of the two inputs. In particular dim W>=2d for a proper extension. When dim W=2d, this coset map is bijective. No polynomial or field multiplication assumption was needed.

Pair input and output digits in the no-carry integer encoding, with inherited digits first. Open h new pairs of coordinates inside a doubling (0<=h<=d). The allowed high input and output quotients each have p^h values. The zero input coset contributes all p^d old points; each of the p^h-1 nonzero allowed input cosets contributes exactly p^h points. The exact count below the new digit cutoff is therefore

    p^d+(p^h-1)p^h.

For a larger-than-doubling extension this remains an upper bound, by injectivity. More generally if h_in input digits and h_out output digits have been opened, the bound is p^d+(p^h_in-1)p^h_out, with equality in a doubling. Thus staggering input and output alone cannot beat the bottleneck at a total of d new digits. In particular the paired cutoff at h=d/2 has about p^d labels in a board of length B^(3d) with B=2p-1. This is a true between-scale restriction, not an artifact of using the usual square map.

## 2. Physical changing charts, with old labels literally unchanged

Fix p odd. Use a tower of nested finite fields of dimensions 1,2,4,8,... over F_p, extending the vector-space basis at each stage. Use f_j(z)=U_j(z²), where U_j is an invertible F_p-linear map. Extend U_j to U_(j+1) by preserving it on the old space and choosing an arbitrary invertible linear map on the new basis complement. For instance negate one new coordinate at every stage. Then f is planar at every level, since its derivatives are linear bijections plus constants. The new reading can change genuinely and may choose which new elements show up early, but on the old field both the input and every output digit are exactly unchanged. Encode each input/output coordinate pair as consecutive base B digits in [0,p-1]. Pair sums do not carry. Additional old-cutoff elements cannot arise later: a newly opened input has a nonzero new input digit and so cannot enter the old range.

## 3. Several independent readers partly fill the gap

Take k independent copies (“lanes”) of these charts. Begin at dimension 1 in each lane. Double them in round-robin order, appending the new coordinate pairs to the global digit schedule, never inserting anything into the existing positions. At every finite stage an equal integer sum determines independent sums in each lane, each of which determines a unique unordered pair of lane inputs. Across k lanes there are at most 2^(k-1) different unordered global pairs: match the members independently and divide by simultaneous reversal, with repeated pairs causing no increase. This cap holds for the infinite union, and translating all labels by one makes them positive.

Let D be the sum of the current dimensions before a step, and d the dimension of the lane currently doubled. At h of its d new coordinate pairs, the count below B^(2(D+h)) is exactly

    p^(D-d) [p^d+(p^h-1)p^h].

It is at least a fixed multiple of p^(D-d+max(d,2h)). The ratio (D-d+max(d,2h))/(2(D+h)) is minimized over real h at h=d/2, where it is D/(2D+d). Round-robin doubles a smallest lane, so D>=kd. Comparison with the previous base-B digit cutoff now gives, for all large X and not just completed stages,

    A(X) >>_(p,k) X^[ (log p/log(2p-1)) k/(2k+1) ].

Conversely, in any serial schedule of these doublings (all lane dimensions powers of 2), the global largest lane dimension must increase infinitely often if there are infinitely many steps. When it increases, that lane started at the current largest dimension d, and D<=kd. At its midpoint the exact formula forces density no better than the displayed exponent along those cutoffs. Thus round-robin attains the best uniform exponent in this specific full-chart, serial-doubling model. For k=2 this gives explicit cap two with exponents approaching 2/5 as the fixed prime grows; Pliego attains 2/5 by a different method. No fixed p and k give square-root order, and increasing the independent lane count also increases the cap. The replay checks a genuinely signed reading change, exact old-prefix equality, cap two, and the full two-lane profile through 729 labels.

The restriction matters for choosing the next move: with saturated old Sidon charts, changing the shape of f alone cannot alter the exact landing multiplicity. To cross the plateau at fixed cap one must either allow nonsaturated domain or output prefixes, coordinate the lanes so their competing matchings do not multiply, or leave this no-carry representation.
