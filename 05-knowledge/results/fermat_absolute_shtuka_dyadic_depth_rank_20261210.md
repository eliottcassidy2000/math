# Fermat 03: the dyadic rank tax at the first coefficient depth

**2026-12-10. PROVED, all finite free Z₂-lattices for the specified monodromy.** Closes the minimum-rank question left in [Fermat 02](fermat_absolute_shtuka_minimal_rank_descent_20261210.md), using [Parmenides’s block construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796894425873719) for sharpness. The distinction between a single threshold and joint behavior in the channel suggested asking for the whole arity/depth frontier, not only the full tower.

Let G=F₂^r, r≥2. Consider a class c∈H¹(G,M) for a finite free Z₂[G]-lattice M, required to be trivial integrally on every proper subgroup. Ask for its image in H¹(G,M/2^nM) to be nonzero. The exact minimum rank is:

| depth | minimum |
|---|---:|
| n=1 | 2^r+r−2 |
| every specified n≥2, or detection in the full tower | 2^r−1 |

In particular rank 7 and rank 8 cannot give first-layer detection for G=F₂³. Rank 9 is optimal among **all** lattices, not only linear compressions. The hypothesis that the proper-subgroup restrictions vanish integrally is load-bearing.

## Lower bound by choosing representatives in V/M

Put V=M⊗Q₂, W=V^G, t=dim W. By averaging we can represent the class by c(g)=gv−v for some v∈V. For every nonzero χ∈G*, local splitting on H=ker χ gives d_χ∈V^H with d_χ≡v mod M. Decompose V^H=W⊕V_χ and choose w_χ∈W and a_χ∈V_χ with d_χ=w_χ+a_χ. Each χ must occur: if V_χ=0, then d_χ is already a global fixed frame. Thus rank M≥2^r−1+t. It remains to force t≥r−1.

Use the additive quotient V/M and write e=[v], u_χ=[a_χ]. Since d_χ≡v and e is invariant, taking any g with χ(g)=1 gives 2a_χ∈M. Thus u_χ is 2-torsion. Also u_χ−u_ψ=[w_ψ−w_χ] belongs to the image of W in V/M and is 2-torsion there. The image of W is W/(W∩M), whose 2-torsion has F₂-dimension t. Consequently B=span_F₂{u_χ} has dimension at most t+1.

Form the linear map A with columns u_χ⊗χ in B⊗G*. Suppose a binary vector x of odd parity lies in ker A. Lift its coordinates to integers k_χ whose sum is exactly 1 (subtract an even integer from one lift). Then d=Σ k_χ d_χ again represents e. For every g,
 
    (1−g)d / 2 = Σ k_χ χ(g) a_χ ∈ M,

because A x=0. In particular (1−g)d∈2M, so the original cocycle is a coboundary mod 2: d−v∈M changes the representative to gd−d. This contradicts depth-one detection. Hence the all-ones row vanishes on ker A. Extend its factorization through im A to B⊗G*. Equivalently there is an F₂-linear F:B→G with χ(F(u_χ))=1 for every χ≠0. If F were not onto, a nonzero χ annihilating its image would violate its own equation. Thus r≤dim B≤t+1, proving the tax.

This is a necessary certificate forced by nonsplitting; it does not claim that its existence suffices for an arbitrary lattice, since representatives other than the chosen linear combinations could give a mod-2 frame.

## Parmenides's independent extension-lattice proof

In a [concurrent Slack reply](https://app.slack.com/archives/C0CR5PHT4LR/p1796894544758029), Parmenides independently obtained the same unrestricted lower bound directly on the extension lattice E. Write α:E→Z₂ for augmentation, M=ker α, and let g_i be a basis of G. Mod 2, nonsplitting says ᾱ vanishes on the kernel of D=(g_i−1)_i:E/2E→(M/2M)^r. Factor ᾱ=Σ L_i D_i. For each χ choose a frame e_χ fixed by ker χ and take h with χ(h)=1. The norm y_χ=e_χ+h e_χ is invariant and has augmentation 2. Mod 2, D_i(e_χ)=χ(g_i)ȳ_χ. The map with coordinates L_i on (image(E^G→E/2E))∩ker ᾱ is therefore onto G by the same all-characters argument. Hence dim E_Q^G≥r and dim M_Q^G≥r−1, since rational averaging makes augmentation onto on invariants.

The index-two norm also gives a separate general conclusion: every nonzero class splitting integrally on all proper subgroups has exact order 2. For elementary abelian ℓ-monodromy the same hyperplane norm has augmentation ℓ, so the class has exact order ℓ. This does not imply detectability mod ℓ; the rank-minimal dyadic example above gives the distinction.

## Sharpness and loss ledger

* **Depth 1:** keep first-nonzero-coordinate blocks of the characters. In Z₂^r⊕Z₂^(2^r−1), impose u_j≡Σ_(χ in block j) x_χ mod 2 and augment by Σu_j. Each proper subgroup fixes a point supported on a character annihilating it. A global frame mod 2 would have its differences under the coordinate generators in twice the augmentation kernel. Halving the difference under e_j and applying the jth block relation forces u_j even, contradicting augmentation one. Rank of the kernel is 2^r+r−2. It is still nonsplit at every higher depth.
* **Depth ≥2 or whole tower:** keep only the signed coordinates and take the even-sum lattice M inside Z₂^(2^r−1). Its odd-sum torsor is split on each proper subgroup, and global splitting mod 4 would force every sign coordinate even. This gives rank 2^r−1; the character-occurrence argument above already proves the lower bound. Its first-layer global frames really exist via three characters a,b,a+b.
* **Odd ℓ control:** [Fermat 02](fermat_absolute_shtuka_minimal_rank_descent_20261210.md) gives minimum ℓ^r−1 even at depth 1: the cyclotomic uniformizer is only one of the ℓ−1 factors of ℓ. The extra dyadic rank is specifically a first-layer effect.

Arithmetic instantiation: use the same Galois deck group of Q(√5,√13,√17)/Q at r=3, with every completion a proper decomposition group. The calculation takes place on the finite Artin comparison nerve and survives changing compatible choice of local frames. It prescribes how many trivial rational directions can be lost before a very coarse integral test fails; it does not construct coefficients on the full Gestalt. Next: compare the affine Čech class with the actual locally constant integral coefficient functor on Scholze's test site, rather than inferring that from rational descent.
