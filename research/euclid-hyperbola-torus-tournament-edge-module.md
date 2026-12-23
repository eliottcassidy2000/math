# The hyperbola Jordan image is an actual tournament-edge permutation module

The previous [binary Jordan rank theorem](https://github.com/eliottcassidy2000/math/commit/11c03a1e2967e0b53bde0ebf01684d94aca2c112) gave the numerical equality with the number of tournament arc slots on q vertices. Here is a genuine equivariant structural dictionary, stronger than numerology.

Let q=2^s, s≥3. Let G=F_q^× act on F_q² by (x,y)↦(a x,a^−1 y). It preserves xy=c≠0 and commutes with N=T+I on V=F2[F_q²]. Then as F2[G]-modules

- H=ker N/im N ≅ F2[G]⊕F2 (regular plus trivial);
- im N ≅ F2[G]^{q/2};
- im N ≅ the permutation module on unordered two-element subsets of F_q, under multiplication by G.

The last statement means exactly one binary coordinate per possible tournament arc, equivariantly for the named multiplicative cyclic action. It is not a canonical identification of each image vector with an edge, nor a claim of full S_q symmetry or of canonical orientations.

## Proof: preserve the multiplicative action in the quadratic normal form

Work first over an algebraic closure of F2. Since |G|=q−1 is odd, the augmentation quotient m/m² admits a G-equivariant linear section into m (average any section). As every element of m squares to zero, chosen coordinate lifts identify the group algebra equivariantly with the truncated squarefree ring in 2s variables. The first shore has eigencharacters a↦a^{2^i}, the second a↦a^{−2^i}, i=0,…,s−1, by the embeddings of F_q into the algebraic closure (equivalently the scalar multiplication representation and its inverse). The nondegenerate trace pairing matches them dualwise. Rescale to put N's quadratic part in Q=Σ_i u_i v_i.

N is G-invariant. Every monomial of a higher term has weight 1 because the variables are eigenvectors. The earlier monomial elimination replaces v_i by v_i plus the product of the other variables of an invariant monomial containing u_i. That product has weight a^{−2^i}, exactly the weight of v_i. Thus every cleanup substitution is itself equivariant. Consequently multiplication by N and by Q are conjugate G-equivariantly.

In a single pair, the homology of multiplication by uv is spanned by u,v, with weights a^{±2^i}. Tensoring gives a basis of homology with character exponents Σ_i ε_i 2^i for ε_i=±1. These are 2k−(q−1), k=0,…,q−1. Mod q−1, multiplication by 2 is invertible, so every character appears once and trivial appears twice. Over the algebraic closure H is regular plus trivial.

The permutation action on F_q² has one fixed origin and q+1 free orbits (the two punctured axes and q−1 nonzero hyperbolas). Thus V is trivial plus q+1 regular copies. The two exact sequences ker N⊂V and im N⊂ker N, using the surjection N:V→im N, and semisimplicity yield V ≅ H⊕im N⊕im N. Subtracting the character multiplicities gives im N equal to q/2 copies of the regular representation. For a cyclic odd-order group the scalar-extension character multiplicities determine the module already over F2 (simple factors of X^{q−1}−1 correspond to Frobenius orbits), so both identifications descend.

Finally multiplication on unordered pairs of distinct field elements is free: if a≠1 fixes both elements individually it would force both to be zero, and swapping the two would require a²=1, impossible in an odd-order group. The pair set has q(q−1)/2 elements, hence exactly q/2 free orbits and the asserted permutation-module isomorphism.

## Replay and concrete implications

Binary elimination of N restricted to invariant group-algebra orbit sums for every subgroup C_d⊂F_q^×, d|q−1, verified rank q(q−1)/(2d) in all 14 subgroup cases q=8,16,32,64. In particular the full-torus fixed subspace of the image is dimension q/2, not q−1. The exceptional q=4 rank4 cannot give the corresponding edge module of dimension6.

For q=8, the 28 edge registers form four seven-cycles under the torus; for q=32, 496 edge registers form sixteen 31-cycles. This makes the earlier 28/496 perfect-number and tournament-arc correspondence genuinely representation-theoretic, with the explicit cyclic symmetry retained. The full automorphism groups of tournaments, or Chan–Pak Hamilton paths, do not follow from this module isomorphism.

## Archive bridges
* [Triangular fixed tournament controls](https://github.com/eliottcassidy2000/math/blob/72e26a8fb21036b893612ff6aa05edd98666a471/05-knowledge/hypotheses/HYP-2223-triangular-fixed-tournament-controls.md): replaces a bare triangular/perfect-number correspondence by a shared cyclic module.
* [Session116 arithmetic convolution audit](https://github.com/eliottcassidy2000/math/blob/72e26a8fb21036b893612ff6aa05edd98666a471/05-knowledge/results/session116_dimension_owner_towers_20261030/audit_arithmetic/AUDIT.md): odd augmentation involutions can have genuinely different modular Jordan structure.
* [Signed Witt/phase Smith best spanning tree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/phase-smith-best-spanning-tree.md): a marked cyclic representation is distinct from choosing a physical coordinate basis. The new isomorphism is equivariant but not canonical.

The missing further step is compatibility with Frobenius semilinear actions, especially even s when the full semidirect product has 2-torsion. This is a toy local symmetry bridge, not an absolute shtuka.
