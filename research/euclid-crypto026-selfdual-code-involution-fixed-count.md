# Exact involution fixed-point census on binary self-dual subspaces (rotation 52/223)
[000026 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000026-ekex-from-code-equivalence), abstract self-orthogonal spaces and coordinate involutions, inspires standalone finite geometry. No code-equivalence algorithm, cryptographic construction, or security analysis.

Let C≤F₂^(2m) satisfy C=C^⊥ (ordinary coordinate dot product). All codewords have even weight, and C contains all-ones vector 1. Thus C/<1> is Lagrangian in even hyperplane quotient, symplectic rank2M, M=m−1. Coordinate-permutation automorphisms are ordinary stabilizers of these subspaces. Count those fixed by an involution g with r disjoint transpositions, 1≤r≤m.

## Exact fixed-point criterion
Let v_i be pair-indicator of swapped coordinates, D=span(v_1,...,v_r). In coefficient basis identify D with F₂^r equipped with a NEW ordinary dot product (physical v_i have mutual dot zero). For L=C∩D, image (g−I)C corresponds exactly to L^⊥ in coefficient dot: actual image coefficients are x·v_i; annihilator of that coefficient image is exactly C^⊥∩D=L. Hence g fixes C iff L^⊥⊆L, i.e. U=L^⊥ is self-orthogonal in coefficient space. In particular:
- individual transposition fixes C iff its weight2 pair-vector lies in C;
- product of two disjoint transpositions fixes C iff weight4 union-pair vector lies in C (there are only two possibilities for L: span11 or whole F₂²).
No false inference from a double transposition to its constituents.

## Complete count for every involution
Let d=r when r<m, else d=m−1 (D contains physical all-ones precisely at r=m). For r=m, U automatically lies in even coefficient hyperplane; this imposes no extra condition beyond self-orthogonality. Let T_r(h) be number of self-orthogonal h-subspaces of F₂^r. Write S(2a,h)=∏_(i<h)(2^(2a−i)−2^i)/(2^h−2^i), count of h-dimensional symplectic isotropic spaces (0 outside 0≤h≤a). Then
 T_r(h)=S(r−1,h) if r odd;
 T_r(h)=S(r−2,h−1)+2^h S(r−2,h) if r even
because even hyperplane has nondegenerate alternating restriction if r odd and radical ones if even. The even formula counts containing radical vs graph lifts.

For each U of dimension h (h≤d), L=U^⊥ prescribed, its image L' in symplectic quotient has dim d−h. Reduced space after removing L' has symplectic parameter M−d+h; D' has isotropic dimension h. Need a Lagrangian avoiding D'. Number is
 2^[h(M−d)+h(h+1)/2] · ∏_(i=1)^(M−d)(2^i+1).
Indeed choose Lagrangian in D'^⊥/D' (parameter M−d), lift its graph into D' by h(M−d) bits, then choose Lagrangian complement of D' in residual 2h symplectic space; such complements are graphs of symmetric h×h matrices, 2^C(h+1,2). This explains the named local symmetric matrix register.
Therefore exact number fixed by g is
 N(m,r)= [∏_(i=1)^(M−d)(2^i+1)] · Σ_(h≤d) T_r(h) 2^[h(M−d)+h(h+1)/2].
Total self-dual spaces ∏_(i=1)^M(2^i+1). These are labeled counts, not full Burnside enumeration across other cycle types.

## Weight-two split and distribution
All weight-two words in C are disjoint pairs, and each contained pair splits off a repetition coordinate block C₂. Thus transpositions individually fixing C generate a direct product of independent pair swaps. If X=#weight-two codewords, exact factorial/binomial moments count matchings:
 E C(X,j)=(2m)!/[2^j j!(2m−2j)!] · Π_(i=1)^(M−d_j)(2^i+1)/Π_(i=1)^M(2^i+1),
 d_j=min(j,M).
At X=m−1 the last pair follows by adding all-ones, so impossible exactly m−1; either all m or ≤m−2. Full law by ordinary binomial inversion. The involution formula additionally counts nontrivial coisotropic combinations invisible to the individual-transposition group.

Exhaustive enumeration n≤8: [{"n":2,"codes":1,"H":[1]},{"n":4,"codes":3,"H":[1,3]},{"n":6,"codes":15,"H":[3,3,7]},{"n":8,"codes":135,"H":[15,15,7,39]}]. Notably n8: 135 total, fixed counts 15,15,7,39 for r1,2,3,4. Fixed-point-free involution count39 versus only 1 code containing every one of its four pair-vectors. This is a literal hidden-coisotropic symmetry register, not merely repeated pairs.

Three roots:
[Odd-margin involution cut codes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/odd-margin-involutions-even-cut-noise-codes.md): physical vs coefficient dot product.
[Galois stable Lagrangian coisotropic reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/galois-stable-lagrangian-seed-coisotropic-reduction-and-walsh-plane-count.md): exact stable transport rather than pointwise fixed basis.
[Involution pair dyadic homology](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/involution-pair-dyadic-homology-reduction.md): named involutions induce local marks not inferred from order.
Peer [switch-class integral torsion under cycles](https://github.com/eliottcassidy2000/math/commit/962198c00716a581e7f3960f6cbcd6c1238aeb1d) concerns alternating tournament quotient; here actual self-dual code stabilizers give a distinct involution count. No claim about halting encodings or code equivalence.
