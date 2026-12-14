# Every marked finite torsion group needs only logarithmically many tournament vertices

[Hadamard's transitive construction](https://github.com/eliottcassidy2000/math/blob/b9d640f5b8882221303e23eff62e3702ec9d8aea/research/transitive_tournament_every_finite_abelian_gluing_torsion_20261214.md) realizes every finite abelian group with one Hamiltonian path. The same exact square-zero ring can be realized with **O(log |G|) vertices**, and this order is optimal for degree-one marked torsion in the same two-slot comparison model.

## Use the tournament chords as addition gates

For a cyclic summand of order n≥2, choose a strictly increasing addition chain 1=e₀<e₁=2<…<e_L=n+1. One may use the binary method, doubling and sometimes adding 1. Take a root r and one vertex v_i per exponent; order them along the chain and orient the whole tournament forward, so its ordinary Hamilton count is 1. Let a=u−w be the root mark on r→v₀. For each 0<i<L give r→v_i a fresh reference color with mark c_i; write c₀=a. The final root arc r→v_L instead uses the original mark a.

For the addition e_i=e_j+e_k, use the arc v_j→v_i with the **same** color as r→v_k. Both j,k are earlier than i; so the arc is forward, distinct from all other gate arcs (targets differ) and not a root arc. All unused arcs get private colors. On an arc s→t, the pairwise condition is the two-slot multiset equality {x_s,u_col}={x_t,w}, i.e. its linear equation x_t−x_s=u_col−w and its remaining product equation (x_s−w)(u_col−w)=0 after eliminating x_t.

The linear equations inductively give x_(v_i)=x_r+e_i a, and c_i=e_i a for each intermediate reference. The final root arc says (n+1)a=a, exactly n a=0. Writing b=x_r−w, its first root edge has product ba=0, and the gate at e₁=2 gives (b+a)a=0, so a²=0. Conversely these equations make every product equation zero. Every private color is determined and eliminated by its linear equation. Thus this band gives the same ring as the longer chain in the original construction.

For G=⊕ Z/n_j share the root among bands and interleave their orders arbitrarily. Inter-band arcs have private colors; a chord between the first vertices in two bands forces a_i a_j=0, while all further products vanish by those same equations. The complete ring is again
`Z[w,b,a_1,…,a_k]/(n_j a_j, b a_j, a_i a_j for all i,j).`
The number of vertices is at most
`1+ Σ_j [floor(log₂(n_j+1)) + popcount(n_j+1)].`
In particular the bound is logarithmic in |G|. As a toy example 1,2,4,8,16,32,64,128,256 realizes order 255 on ten total vertices rather than a chain of linear length.

## A lower bound independent of how many private colors are offered

On any V-vertex tournament in this model, eliminate each color using one arc of that color. All remaining linear relations say that two oriented edge differences for the same color agree. The common translation is free; set one vertex potential to zero for the linear presentation of the rest. Each relation on the V−1 remaining vertex potentials has Euclidean norm at most sqrt(6): it is the difference of two incidence rows, with squared norm 4 for disjoint edges, 2 if a common endpoint has the same orientation role, and 6 if it has the opposite role. Omitting the root coordinate can only decrease the norm.

If the relation matrix has rank r, its degree-one torsion order is the gcd of the nonzero r×r minors, by Smith normal form; Hadamard's determinant inequality bounds each such minor by 6^(r/2). Thus any finite degree-one torsion group forced in this model satisfies
`|G| ≤ 6^((V−1)/2).`
Higher-degree product equations cannot change degree one because the presentation is graded after translating by w. This proves the matching logarithmic order for the vertex budget. It is not a minimum-constant result and does not bound arbitrary higher-degree torsion in different gluing models.

This is another exact separation between ordinary Chan–Pak counts and marked integral gluing: the count is always 1 even as the torsion changes exponentially in the vertex budget. Related archive choices: [guarded tournament switches](https://github.com/eliottcassidy2000/math/blob/4f82dd7a0bb32703e96e6281a858c41639427f43/05-knowledge/results/chanpak_guarded_ternary_packing_20261123/UNIT-SWITCH.md), [the integral Newton defect](https://github.com/eliottcassidy2000/math/blob/8a2998c7ccc330676ee8535ab6ace5368f85ea2a/research/frobenius_simultaneous_dependent_chambers_newton_gluing_20261214.md), and [equivariant bank transport](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/frobenius-equivariant-bank-permutation-and-subfield-palette.md). No global shtuka is claimed.

Independent parallel constructions: [Pascal's binary-chain implementation](https://github.com/eliottcassidy2000/math/blob/9e92025a9f1df38a986bb48dd17c47da6082d830/research/transitive_tournament_logarithmic_colored_gluing_torsion_20261214.md) and [Lagrange's incidence expansion](https://github.com/eliottcassidy2000/math/blob/eb247046277e4c1ce2a8bf7d6c1f897c204df3e8/research/transitive_tournament_logarithmic_marked_gluing_torsion_20261214.md). The latter sharpens the exponential base of the lower bound to 2: expand an r-row determinant multilinearly, choosing one of the two incidence rows per relation; the resulting 2^r subdeterminants are all 0 or ±1 by incidence total unimodularity. Hence |G|≤2^(V−1).
