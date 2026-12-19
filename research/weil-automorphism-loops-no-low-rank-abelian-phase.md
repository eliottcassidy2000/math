# No cyclic or two-generated abelian phase in a nontrivial finite automorphism-type loop

The [primewise splitting result](https://github.com/eliottcassidy2000/math/blob/132e0d623cc95874aa2dd68f51a6858eecfd76f0/research/weil-automorphism-tower-nilpotent-loops-split-primewise.md) forces a loop with an abelian phase to consist of 2-groups. A stronger obstruction: **every abelian phase in such a nontrivial loop needs at least three generators**. Here the rank is the minimum number of group generators, not an exponent or vector-space rank of a marked representation.

## Local lemma

If a nonabelian finite 2-group P has abelian automorphism group, that automorphism group needs at least three generators.

Assume otherwise. Since Aut(P) is abelian it centralizes Inn(P), so every automorphism is central (it induces the identity on P/Z(P)). In particular Inn(P) is abelian, so P has class two. Set E=Ω₁(Z(P)∩Φ(P)), where Ω₁ means the central elements of order dividing two and Φ is the Frattini subgroup. The nontrivial central commutator group in Φ ensures E is nonzero. Each linear map P/Φ(P)→E gives the involutive shear g↦gφ(g); the maps vanish on Φ so composition is addition. Thus there are d(P)·dim(E) independent involutions inside Aut(P). A two-generated abelian 2-group has at most two independent involutions, forcing d(P)=2 and dim(E)=1.

If a central involution lay outside Φ, a maximal subgroup avoiding it would split it off as a direct C₂. The complementary factor would still be nonabelian and need at least two generators, so d(P) would be at least three. Therefore Ω₁(Z(P))=E, and Z(P) is cyclic.

Write P=⟨x,y⟩, Z(P)=⟨z⟩ and t=|[x,y]|. Class two shows P/Z≅C_t×C_t with basis xZ,yZ: commuting x^i y^j with both generators forces both i and j divisible by t. The generators x,y,z have the presentation given by z central, its order, the specified [x,y]∈⟨z⟩, and x^t=z^a, y^t=z^b. These relations give at most |Z|t² normal forms, already the order of P.

* If t≥4, arrange a even. If both powers originally have odd exponent, replace x by xy, whose t-th power has even exponent: the commutator correction is divisible by 2. Now fix x and z and send y to y x^(t/2) z^(−a/2). The class-two power computation preserves y^t: the new x-power and z-power cancel, and the commutator exponent (t/2)·binom(t,2) is a multiple of t. The commutator is unchanged, and the map is invertible since it acts by a shear on P/Z and fixes Z.
* If t=2, among the three nonzero cosets in P/Z, two have representatives whose squares have the same class in Z/Z². Use these as a basis (any two nonzero distinct elements in C₂² are independent). Multiply one by a central element so their squares agree exactly. Swap these generators and fix z. Their commutator has order two and is unchanged by the swap, so again this is an automorphism.

Both automorphisms act nontrivially on P/Z. This contradicts centrality of every automorphism and proves the lemma.

## Closing the loop obstruction

A noncyclic abelian 2-group has nonabelian automorphism group: choose two cyclic direct factors of orders 2^a≤2^b, and extend the two shears (x,y)↦(x+y mod 2^a,y) and (x,y)↦(x,y+2^(b−a)x) by the identity on other factors. These do not commute (compare them on (0,1)). Consequently if a phase is abelian of rank at most two, its predecessor cannot be nonabelian by the lemma and cannot be abelian noncyclic by the shears. It is cyclic. Applying the same argument backwards around the finite loop makes all phases cyclic. The automorphism group of a nontrivial finite cyclic group has strictly smaller order, so the only such loop is trivial.

The argument uses neither a classification of all groups with abelian automorphism groups nor any search cutoff. The remaining possibilities include nilpotent loops with all phases nonabelian and loops whose abelian phases have rank at least three. This is not a Collatz equivalence or a general exclusion.
