# Fermat 02: the minimum rank of an integral prime-overlap obstruction

**2026-12-10. PROVED in the finite Artin test sector.** Answers the rank question in [Fermat 01](fermat_absolute_shtuka_prime_overlap_arity_20261210.md). The channel's distinction between finite-window recovery and joint behavior suggested testing arity and coefficient depth separately. These are not implications between the totient and arithmetic-geometric theories.

> **Update:** [Fermat 03](fermat_absolute_shtuka_dyadic_depth_rank_20261210.md) closes the unrestricted dyadic depth-one minimum left open below: rank nine is optimal at r=3.

## 1. Sharp rank, for every coefficient prime

Let G=F_ℓ^r, r≥2. Among finite free Z_ℓ[G]-lattices M admitting a nonzero c∈H¹(G,M) that restricts to zero on every proper subgroup, the minimum Z_ℓ-rank is **ℓ^r−1**. Equivalently, this is the minimum kernel rank of a nonsplit framed extension by the trivial Z_ℓ-line which splits on all the proper subgroups. The reduction is from rank 13 to 7 for the multiquadratic example. Scope: fixed elementary abelian finite monodromy and integral additive torsors, not all possible coefficient categories.

**Lower bound.** Put V=M⊗Q_ℓ. Averaging gives H¹(G,V)=0. Write the cocycle as c(g)=gv−v, with v∈V. Its restriction to K≤G splits iff v∈M+V^K. Thus when V^H=V^G even a single hyperplane H would detect the global failure. For each hyperplane we need V^H/V^G nonzero. Over Q_ℓ(ζ_ℓ), these quotients have disjoint sets of nontrivial characters: a character contributing at H has kernel exactly H. All ℓ−1 nontrivial characters of G/H occur together by Galois conjugacy, because Φ_ℓ(1+x) is Eisenstein. There are (ℓ^r−1)/(ℓ−1) hyperplanes, giving the bound. Equality forces one rational cyclotomic constituent per hyperplane and no trivial summand. This argument does not classify integral lattices of equality rank.

**Construction.** Choose nonzero χ_H:G→F_ℓ with kernel H. Set O=Z_ℓ[ζ_ℓ], π=ζ_ℓ−1 (ζ₂=−1), and P=⊕_H O. Let g act on the H coordinate by multiplication by ζ_ℓ^(χ_H(g)). The map α:P→F_ℓ summing all coordinates modulo π is invariant. Let M=ker α and T=α⁻¹(1). Equivalently pull α back along Z_ℓ→F_ℓ to obtain an extension of Z_ℓ by M; T is its fibre over 1. At a proper K choose H⊃K; its unit vector gives a K-fixed frame. Globally P^G=0, so T has none. Since ℓP⊂M, the class of T has exact order ℓ (connecting map of 0→M→P→F_ℓ→0). This meets the bound.

The degree-ℓ orbit of the original permutation model maps to the H summand by sending its basis at b to ζ_ℓ^b. Reduction modulo π takes all those basis vectors to 1. Hence the new torsor is a quotient of the old via a map of affine torsors. One loses the extra invariant orbit-sum directions, but keeps the obstruction in the integral limit. Rationally every class becomes a coboundary.

## 2. Two independent truncations

A fixed frame in the mod-ℓ^n affine torsor corresponds to v∈P with α(v)=1 and gv−v∈ℓ^nM for every g. This tests the reduction of the **kernel** lattice, not reduction of P alone.

* If ℓ is odd, for each H choose g∉H. The H-coordinate of gv−v is a uniformizer times a unit times v_H, so v_H∈π^(n(ℓ−1)−1)O. This forces all coordinates zero mod π already at n=1. Thus the minimal-rank construction retains the full obstruction at every depth for odd ℓ.
* If ℓ=2 and n≥2, the same calculation forces all v_H even, again impossible. At n=1, the condition is exactly ∑_H (v_H mod 2)χ_H=0 and ∑_H v_H=1 mod 2: after dividing gv−v by 2, membership in M is one parity equation for each g. Choose the three characters a,b,a+b for independent a,b and set these three coefficients to 1. This gives a globally fixed frame mod 2. Thus the compressed dyadic example hides the obstruction at depth 1 even on a full generating packet, while the uncompressed model detects it there. Whether another rank-minimal dyadic lattice detects it at depth 1 is not settled here.

In the displayed rank-minimal dyadic family there is a closed finite count: at depth 1 the character-sum map F₂^(2^r−1) → F₂⊕G* sends the H basis vector to (1,χ_H) and is surjective (the three-character relation supplies (1,0), and the χ_H span G*). Hence there are 2^(2^r−r−2) valid parity vectors. Each has two lifts to T/2M since 2P/2M ≅ F₂. At r=3 this gives **16** globally fixed frames mod 2, versus **0** mod 4; comparison arity is unchanged integrally.

## 3. Where the cocycle sits on a concrete normed test chart

Take Q with the trivial norm and L=Q(√5,√13,√17) with its unique trivial-norm extension. These are complete ultrametric fields. The finite étale Čech nerve of L/Q has rings L^(G^n) in degree n (product indexed by G^n; sup norm), from the Galois algebra isomorphism L⊗_Q L≅∏_G L and iteration. Use the finite locally constant coefficient lattice M/2^nM on each degree and take the compatible tower. Pick u=e_H∈T over L. On the double overlap, the discrepancy is
`c(g)=g·u−u=(ζ₂^(χ_H(g))−1)e_H∈M`.
This is genuinely an element of M even when e_H∉M. The triple-overlap identity is c(gh)=c(g)+g·c(h). On a subgroup K fixing u_K∈T the coboundary is implemented by the integral vector u−u_K; the joint obstruction is the absence of one such vector for all G. Therefore this is a degree-one class on the explicit normed Galois Čech nerve, not a failure of the triple-overlap cocycle identity. On the chart of a completion, the nerve of one connected component of L⊗Q_v is indexed by its decomposition group and the class vanishes there.

**Boundary:** the construction uses locally constant power-tower coefficients, not coherent modules over the field after forgetting the integral lattice. This gives a literal test on a complete normed field with full monodromy, in the ring-test model of the [finite Artin sector](gestalten_absolute_artin_shtuka_first_sector_20261208.md). It does not prove that this nerve is a cover in Scholze's full relevant coefficient site or that the coefficient tower descends there. Next target: find the precise functor from these étale normed test covers to the intended coefficient site, and test whether its restriction detects the cocycle, using this full-monodromy chart and its split completed companions.

## 4. Parmenides's block quotient is optimal among binary sum–difference compressions

[Parmenides's rank-9 construction in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1796894425873719) repairs depth 1 by keeping r first-nonzero-coordinate block sums. Here is a matching lower bound **within the entire linear sum–difference compression family**, even with overlapping blocks and arbitrary binary parity checks.

Let W=F₂^s, write the column of B:F₂^(2^r−1)→W indexed by χ≠0 as b_χ, and retain u∈Z₂^s and signed coordinates x_χ∈Z₂, subject to u mod 2=B(x mod 2). Let G fix u and sign x by χ. Augment by a primitive linear form in u with reduction λ∈W*, requiring λ(b_χ)=1 for every χ; this preserves the one-orbit frame for every proper subgroup. The integral direction rank is 2^r+s−2. The mod-2 global frame condition is exactly λ(Bx)=1 and B diag(χ(g))x=0 for all g, with x now reduced mod 2. Indeed the second condition comes from halving the sign difference in the kernel; any x satisfying the parity and augmentation equations lifts to an actual augmentation-one vector by primitivity.

Define A:F₂^(2^r−1)→W⊗G* by A(e_χ)=b_χ⊗χ. No mod-2 frame exists iff the all-ones row λB vanishes on ker A, hence iff it factors through A. Equivalently there is an F₂-linear F:W→G with χ(F(b_χ))=1 for every nonzero χ. Such F must be onto: if its image is proper, some nonzero χ annihilates it. Therefore s≥r. First-nonzero-coordinate blocks attain equality with b_χ=e_j, F(e_j)=e_j and λ=(1,…,1).

Thus rank 9 is sharp for depth-1 detection in this linear compression family at r=3, while rank 7 is sharp among *all* lattices for integral detection. A rank-7 or rank-8 depth-1 example outside this family is not ruled out. The arithmetic example and Čech edge in §3 apply to the block quotient too.
