# The harmonic Berggren tetrahedron has the same marked stencil at 3 and 5, but a new axis at 5

## The literal three children and their fourth boundary

Parameterize the primitive triple by coprime m>n, t=m/n. The three Euclid parameter maps of the [Berggren tree](https://www.sciencedirect.com/science/article/pii/S0022314X1730344X) are
```
t ↦ 2−1/t,     t ↦ 2+1/t,     t ↦ t+2.
```
They can also be checked by substituting (2m−n,m), (2m+n,m), and (m+2n,n) in (m²−n²,2mn,m²+n²). Their images of the parent interval (1,∞) are (1,2), (2,3), (3,∞). Thus the parent-to-children move has **three gaps, four named endpoints**. Marking the parent as the distinguished fourth port is a local rooted incidence model; neither the infinite tree nor this rational line is a degree-three Moore graph.

Put x=t−2. The four boundary marks become Q={−1,0,1,∞}, a harmonic quartet, with shift-centered halfturn J:x↦−1/x. On the four named marks J is exactly (−1 1)(0 ∞) at every odd prime. Any Boolean read on those four marked labels, e.g. edge switching differences on their K4, therefore sees the same signed-permutation stencil at 3 and 5. In the distinct Rule 90 interpretation, rows 3 and 5 are the abstract two-direction Boolean square (1+z)(1+z²) and (1+z)(1+z⁴), with unit weight on each corner; their *physical* spacing is different. Neither abstract stencil by itself detects a fixed direction outside the named quartet.

Here the hidden read is concrete: the projective fixed equation is x²=−1.
- At p=3 the quartet exhausts P¹(F₃); there are no fixed directions. The halfturn swaps two pairs.
- At p=5 exactly two directions are left over, x=±2. These are precisely the new fixed pair. In the original t chart the added pair is {0,4} modulo 5.
- At an arbitrary odd prime the same stencil has two fixed directions iff p≡1 mod 4; at larger split primes those directions need not exhaust the complement.

Equivalently the four-point automorphism jumps the other way: over F₃ every permutation of the quartet comes from PGL₂(F₃) (sharply three-transitive and the whole line has size four); over F₅ its stabilizer has order eight, since the anharmonic orbit {-1,2,1/2} has three distinct values there. Keeping the complement distinguishes these cases even though the marked halfturn is identical.

## Why the new pair has exactly fifteen peers

Over F₅ every unordered pair of projective directions determines a unique nonidentity involution in PSL₂(F₅) fixing those directions pointwise: conjugate the pair to {0,∞} and use x↦−x, whose determinant class is a square. Conversely every involution in PSL₂(F₅) is split since an SL₂ representative squares to −I and −1 is a square. Thus the 15 unordered pairs of the six directions correspond equivariantly to the 15 involutions of [PSL₂(F₅)≅A₅, the icosahedral rotation group](https://doi.org/10.1017/S001309150001806X). In the five-letter action a double transposition (ab)(cd) is the edge joining disjoint duads {a,b} and {c,d} in KG(5,2), the Petersen graph. As a spatial rotation it is a half-turn through a pair of opposite icosahedron edges (30 edges give 15 axes; the other rotation types have orders three and five). The group action identifies these carriers once an A₅ marking is chosen; it is not a map from every prime to a Petersen edge. See also [Dolgachev's geometric Petersen–icosahedron comparison](https://sites.lsa.umich.edu/idolga/wp-content/uploads/sites/1334/2024/08/petersen-Dolgachev.pdf).

## Three Euclidean types and five spherical types, literally

For the regular map {p,q}, its flag triangle has angles π/2,π/p,π/q; 1/p+1/q relative to 1/2 determines the sign of curvature. Duality exchanges p,q. The flat ordered integer solutions are square {4,4}, triangular {3,6}, and hexagonal {6,3}. The spherical ordered solutions are tetrahedron {3,3}, octahedron {3,4}, icosahedron {3,5}, cube {4,3}, and dodecahedron {5,3}. The exact duality-preserving comparison is along three branches:
```
diagonal p=q:  {4,4} → {3,3};
p=3:           {3,6} → {3,5}, {3,4};
q=3:           {6,3} → {5,3}, {4,3}.
```
These are comparisons of regular *maps* by curvature, not continuous deformations of their integer incidence data. The dual pairs can also literally be glued by taking edge midpoints: the three spatial medial maps are the octahedron (from the tetrahedron), cuboctahedron (cube/octahedron), and icosidodecahedron (dodecahedron/icosahedron). Their vertex cycles alternate face-sizes p,q. The planar medials likewise identify the triangular/hexagonal pair (trihexagonal tiling) and fix the square type. A degree-two odd cycle and a degree-three diameter-two Moore graph remain different constructions; the Petersen edge interpretation is supplied by the marked half-turn action above.

For a Fermat number F_m=2^(2^m)+1 with m≥1, the residue 2^(2^(m−1)) squares to −1, including modulo every odd prime divisor. Thus the first Fermat prime 3 is the nonsplit case, 5 is the first split case and the unique case where the two added axes exhaust all unused directions, and 17,257,65537 also carry the split pair. The axis equation is shared by later composite Fermat numbers as well; it cannot establish there are only five Fermat primes. Unlike F_m primality, the branch cutoff p=5 here is exact because it asks for exhaustion of the complement of four marks.

Archive transfers: [Fermat primitive CRT sheets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-pythagorean-orientations-primitive-crt-sheets.md), [the frieze wedge's lost leg](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/frieze-wedge-unitary-crt-split-versus-strategy.md), [relative sign and five-torsion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/frieze-shear-wedge-five-torsion-and-relative-sign-descent.md). The shared motif is to preserve a named orientation mark when the quotient or stencil alone would hide it.
