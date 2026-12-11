# Full-face covers forget their voltages in the integral deck module, but not in the Hodge split

The [Platonic and tiling full-face construction](https://github.com/eliottcassidy2000/math/blob/e0b98333a1882e2254ba442bc1cf5b894d38e4ab/05-knowledge/results/riemann_platonic_and_tiling_full_face_voltage_covers_20261211.md) caps one long lift of every base face. The resulting fully ramified cyclic surface has a surprisingly rigid **unpaired integral** homology module, independent of all voltage marks. The Hodge decomposition on a complex realization need not be rigid at all. This supplies a literal geometric example of why an unmarked integral carrier is weaker than marked Hodge data.

Let the base have genus g₀ and F≥2 marked branch faces, each with unit gain at degree n. Write R=Z[t]/(t^n−1), N=1+t+⋯+t^(n−1), and I=(t−1)R. Then, as an integral deck module without its intersection form,

    H₁(capped lift; Z) ≅ R^(2g₀) ⊕ I^(F−2).

This holds at wild primes too and does not assert that the deck action and intersection form together forget the gains.

## Keep the punctures until after computing the kernel

Remove the F branch disks from the base. Choose a free bouquet spine with 2g₀ handle loops and F−1 peripheral loops. Normalize one included peripheral loop x₁ to have gain 1 by rescaling the deck generator. The lifted bouquet's boundary row over R is

    (t−1, t^(a₂)−1, …, t^(a_k)−1),    k=2g₀+F−1.

For each other basis element e_i subtract [(t^(a_i)−1)/(t−1)] e₁, using the integral geometric sum. The new row has only the first entry t−1. Its kernel is the direct sum of the R e_i' for i>1 and the trivial cyclic lattice Z N e₁. Now cap the first peripheral lift, whose boundary is N e₁, removing that last lattice. Each other included peripheral loop has a unit gain, so traversing it n times sums all deck indices once. Its cap kills N e_i, equivalently N e_i' after the first cap. The last peripheral boundary is redundant by the oriented sum of boundaries of the connected lifted punctured surface. Handle coordinates are not killed. Thus the answer is R^(2g₀) ⊕ (R/(N))^(F−2). Multiplication by t−1 identifies R/(N) with I.

In characteristic p, write n=p^a m with p∤m. After adjoining the m-th roots, R gives one Jordan block of size p^a for each of those roots. In R/(N), the block at 1 loses one position, while every other block stays the same. Thus in the hidden homology the block lengths at 1 are p^a (2g₀ copies) and p^a−1 (F−2 copies, omitting zero sizes); all other eigenvalues have 2g₀+F−2 blocks of length p^a. This is a statement about deck monodromy, not crystalline Frobenius.

## Same tetrahedral overlaps and module, different Hodge signatures

For a sphere base place the branch points at distinct finite complex numbers b_i. With positive representatives u_i of the unit gains, a complex realization is the normalization of

    y^n = product_i (x−b_i)^(u_i),      Σ u_i ≡ 0 mod n.

For character ζ↦ζ^(−j), 1≤j<n, the holomorphic differentials are f(x) dx/y^j. At a branch point the valuation condition forces ord_(b_i) f≥floor(ju_i/n): locally x−b_i has order n, dx has order n−1 and y has order u_i. At any other finite point f has no pole. At infinity the cover is unramified, so deg f≤jΣu_i/n−2. Counting the polynomials with these forced factors gives the exact multiplicity

    h^(1,0)_(−j) = −1 + Σ_i {j u_i/n}.

In the tetrahedral five-sheet case use the face-gain vectors (1,1,1,2) and (1,1,4,4). They have the same four marked face overlaps, the same genus four, and the same deck module I², but their holomorphic multiplicities across j=1,2,3,4 are respectively

    (0,1,1,2)   and   (1,1,1,1).

They differ even after relabelling the deck generator. In fact the distinction survives without choosing the Hodge subspace as additional data: the deck-equivariant intersection form distinguishes them. On each complex character space of H¹ its Hermitian form iQ(v,bar w) has positive and negative dimensions equal to the holomorphic and antiholomorphic multiplicities (up to the common sign choice for orientation). Thus a balanced (1,1) character and a definite (2,0) or (0,2) character cannot be identified by an equivariant isometry.

This is an actual marked Hodge example in characteristic zero arising from the Platonic graph construction. It is not a model of the level-11 crystalline filtration, and the cover formula does not by itself provide across-prime gluing or an absolute shtuka.
