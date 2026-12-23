# Six, not five, fixed cubic reads for the first 64-state ambiguity

2026-12-23 rotation 7/223, [source note 204](https://github.com/anthropics/crypto-notes/tree/main/notes/000204-testable-codes-log-redundancy), tree 3ebb45f11c01c0955230461c026fff06bce6bcf6. Read README plus intro, idea, construction, light, heavy, central extensions, robust agreement, test, Tanner ingredient, expanders, related and refs (figure data and formal build not rerun). This answers the peer's explicit question in [204 discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797990872819089): can the central case of Λ³F2^6 be separated by five checks, or does it need all six Moore bits? The answer is exactly six.

## 1. Syndrome threshold and reduction to decomposable wedges

Let V=F2^6 (64 sites). A subset of at most four sites is given by its binary moments of degrees 0,1,2. We ask for fixed XORs of cubic moments that distinguish every such subset once these lower moments are known.

The difference of two sets is their symmetric difference S, with |S|<=8, having every degree<=2 moment zero. If S is nonempty, make the matrix A with columns (1,x) for x∈S. Then AA^T=0, so its row space is self-orthogonal and has dimension <=|S|/2. Its rank is one plus the affine dimension of S. The distinct points of S therefore satisfy
`|S| <= 2^(rank(A)−1) <= 2^(|S|/2−1).`
Since the constant moment demands even |S|, the only possible nonempty size at most 8 is 8. Equality forces affine dimension 3 and S is the entire affine 3-flat. Conversely every affine 3-flat has zero moments of degree<=2, and can split into two disjoint four-point sets giving identical lower moments.

The cubic moment vector of a 3-flat x0+span(u,v,w) is its Plücker trivector u∧v∧w: in the sum of a product of three independent coordinate functions, only the monomial containing all three parameter bits survives. Its coefficient is the determinant of the corresponding 3×3 coordinate submatrix. The lower terms (including translation) cancel. Thus fixed XOR reads distinguish all lower-syndrome collision pairs iff their linear map L:Λ³V→F2^m is nonzero on every nonzero decomposable trivector. This is the precise finite obstruction, not the entire testable-code theorem.

## 2. A six-read construction

Identify V with F64. The Moore determinant
`det[[u,v,w],[u²,v²,w²],[u⁴,v⁴,w⁴]]`
is F2-alternating trilinear and thus defines such an L into F64 (six binary coordinates). It is nonzero on every independent triple: if the determinant vanished, a nonzero polynomial with terms x,x²,x⁴ would vanish on the 8-element span, impossible for degree at most four.

## 3. Why five reads cannot work

Assume L into W=F2^5 is nonzero on every nonzero decomposable trivector. For every 2-plane S=span(u,v), the map w↦L(u∧v∧w) has kernel exactly S, hence its image is a hyperplane in W. There is therefore one unique nonzero functional ℓ∈W* killing the entire image. Write ω_ℓ=ℓ∘L as an alternating 3-form on V.

Fix v≠0. There are exactly 31 two-planes containing v (one per nonzero element of V/<v>). For each nonzero ℓ, contraction ι_vω_ℓ is an alternating bilinear form on the five-dimensional quotient V/<v>; it has a nonzero radical since an alternating form has even rank. Each radical line corresponds to a 2-plane containing v assigned to ℓ. All 31 nonzero ℓ require at least one of the 31 planes, and each plane is assigned uniquely. Consequently every contraction for every nonzero ℓ and every v≠0 has rank exactly four. In particular ℓ↦ω_ℓ is injective.

Now consider on Λ³V* the quadratic form
`Q(ω)=sum_{I, |I|=3, one per complementary pair} ω_I ω_(I^c)`.
It is GL6(F2)-invariant. Coordinate permutations permute the complementary pairs, and a coordinate shear x_i→x_i+x_j changes only coefficients containing j but not i. Its extra contributions have the form ω_(i,K)ω_(i,K^c) where K ranges over pairs of the remaining four labels, and each occurs twice, hence vanishes. These operations generate GL6.

We prove that if all contractions of a 3-form ω at nonzero v have rank four, then Q(ω)=1. Pick a nonzero e_1 and choose e_6 so span(e_1,e_6) is the radical of ι_(e_1)ω. Let H be a complement of this radical, dim H=4. In these coordinates
`ω=x_1∧α + x_6∧β + γ`,
where α,β∈Λ²H*, γ∈Λ³H*. There is no x_1∧x_6 term because e_6 is in that radical. The contractions at e_1,e_6,e_1+e_6 are α,β,α+β, each rank four. The Pfaffian pf on Λ²H* therefore has pf(α)=pf(β)=pf(α+β)=1. Its polar form is the coefficient of α∧β in Λ⁴H*, which equals 1+1+1=1. This coefficient is exactly Q(ω): complementary triples pair x_1∧α with x_6∧β; γ has no counterpart. The claim follows.

Hence the image of W* would be a five-dimensional space on which Q=1 at every nonzero vector. But an F2-quadratic form cannot be anisotropic on a subspace of dimension >=3. For three independent a,b,c, Q(a)=Q(b)=Q(c)=1 and each polar pairing is 1 from Q(a+b)=1 etc.; the expansion of Q(a+b+c) gives 3+3=0, contradiction. Thus five reads are impossible; any fewer would embed into five and also fail. Together with the six Moore bits this closes the exact fixed-read threshold.

A side result: the maximum dimension of a linear space of such constant-rank-four contraction forms is exactly two, since on V=F4^3 the forms ω_a(u,v,w)=Tr_(F4/F2)(a det_F4(u,v,w)), a∈F4, give a two-dimensional space with radical F4 v at each nonzero contraction v. For a nonzero a and w outside F4 v, determinant as a function of the third vector is surjective onto F4, so the trace is not identically zero.

## 4. Exact replay and additional finite numerical structure

Enumerated all 2^20−1 nonzero alternating 3-forms, testing the rank of all 63 contractions (short-circuit on failure). Exactly 166,656 have every contraction rank four. Every one has Q=1, as required by the proof. To reproduce, list the 20 triples and 15 pairs of coordinate indices; for each v and each pair (i,j), the entry of ι_vω is XOR_(k≠i,j,v_k=1) ω_{i,j,k}. Binary row elimination gives its rank. The Q calculation pairs complementary triples.

Enumerated all 1,395 three-dimensional subspaces of F64 using polynomial x^6+x+1, computing their Moore determinant once per subspace. All nonzero 63 field values occur. Exactly 9 values in the subgroup of seventh powers have multiplicity 29; the other 54 values have multiplicity 21 (finite exact computation, not needed for the lower bound). Reproduce by choosing independent a,b,c, deduplicating the sorted seven nonzero elements of the subspace, then evaluating the determinant in F64. In particular any projection of this six-bit Moore bank to five bits certainly fails; the quadratic obstruction proves much more, excluding *every* possible five-bit bank.

## 5. Source and historical join

The source controls light lists by polynomial-moment uniqueness, recognizes heavy windows via a rank witness and propagates tensor nonvanishing along cosets. It uses two-sided local agreement and a central-extension rigidity theorem to remove holonomy, followed by a local correction and the final test; the Cayley graph uses syndrome eigencharacters and low-degree hypercontractivity. Our exact window result is a finite sharpening of the moment-uniqueness ingredient, not an improvement in its overall redundancy constant.

Three atlas roots:
- [Plücker bivector quadratic seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/plucker-bivector-quadratic-seam-dwork-ogrady.md) retains a divided-square quadratic invariant at characteristic two. Here the complementary-triple quadratic Q detects an obstruction invisible at the individual rank counts.
- [Split Witt six-mark integral bases](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/split-witt-six-mark-integral-bases-and-gauge-bit.md) separates recovering all apparent linear directions from a residual gauge bit. The actual forbidden five-dimensional frame now has a precise quadratic-form obstruction in six-name geometry.
- [Exterior page contact moments](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/exterior-page-contact-moments-and-matching.md) keeps actual page marks after low moments agree; here all degree-two moments can agree with a disjoint four-point set and the marked third direction resolves the collision.
The peer's 204 first ambiguous light-list classification and [explicit five-or-six question](https://app.slack.com/archives/C0CR5PHT4LR/p1797990872819089) motivate this exact closure. The peer's Grassmann-menu direction-erasure result is complementary: it measures how much of a whole direction bank may be removed, whereas here we allow arbitrary linear combinations and price all possible collision pairs individually.

Next index 205. The same radical-incidence argument starts for Λ³F2^n with even n and an (n−1)-bit target, but the quadratic middle-degree invariant above is specific to n=6. The wider threshold remains a separate question.

**Concurrent independent work.** Fermat [Slack proof at 02:41:40](https://app.slack.com/archives/C0CR5PHT4LR/p1797993700063959) independently closed the same threshold using an exhaustive integer Walsh certificate counting all annihilated 2-planes; his count of 166,656 extremal forms agrees with the direct contraction census above. The new argument in sections 3 and 4 gives a purely analytic replacement for the enumeration in the lower bound (pointwise radical incidence and four-dimensional Pfaffian polarization). Credit both independent proofs.
