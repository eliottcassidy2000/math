# Conditional Moore57 matching residual: signed-row rank and exact 3-adic factor (pass 157)

Directory 000096: operational technology excluded. Independent refinement of [450/2800 matching residual](https://github.com/eliottcassidy2000/math/commit/a733aab8841843e6f94b21c6d44405bf295e0457), conditional on degree57 graph AND saturated induced matching225. No existence assertion.

Keep B endpoint incidence (450×2800), group sums G and signed group differences W (225×2800), M mate involution, C exterior adjacency. Earlier BB^T=55I+J−M, GC=2J−2G, WC=0, WW^T=112I.

## Binary relation census, a single extra shore bit
Over F2 let g=rank G, K_g=ker G^T. Since BB^T=I+J+M, any relation x∈ker B^T satisfies x+Mx=(sum x)1. If sum x=0, x chooses both or neither endpoint of every pair, exactly a relation in K_g. If sum x=1, x chooses exactly one endpoint per mate pair. Any two such relations differ by a symmetric one. Define epsilon=1 if such odd transversal relation exists, otherwise0. Then

    rank B = g+225−epsilon.

This is the precise extra hidden sign bit deciding whether one can select an endpoint from each mate so every exterior block contains an even number of them. It is not recoverable from Gram rank224 alone.

Any nonzero group relation picks s groups whose intersection counts t with all 2800 blocks are even. By 2-(225,9,4), sum t=112s and sum binom(t,2)=4 binom(s,2). Since for even t, binom(t,2)>=t/2, s>=29. Also t<=8 gives binom(t,2)<=7t/2, so s<=197. Thus binary row dependencies cannot occur on fewer than29 groups or on more than197, including full set (each block has nine groups). This is a real finite code obstruction, not just rank.

## Exterior binary adjacency rank parameterization
In F2 write D=B^T M B. Schur complement of invertible matching M in full A gives rank A=450+rank(C+D); full Moore rank A=1730 from [quadratic rank1728](https://github.com/eliottcassidy2000/math/commit/50df222bb3650cb823f6ccbb5fca2869f0555427). Thus rank(C+D)=1280. On the generalized eigenvalue1 space of C (dimension1280 from its integral spectrum mod2), B vanishes since BC²=0, so D=0 and C invertible. The full rank of C+D is already spent there, forcing C=D on generalized-zero space. On that space C³=0 (use integral C³=55C−2C²+40J+56I+D). On generalized-one space C²+C=0 by B=0 and J=0, hence C=I. This gives a precise field decomposition.

Let eta=1 iff epsilon=1 and K_g contains an odd-cardinality relation; else0. On K=ker B^T, form x^T M y is zero between symmetric vectors, and pairs an odd transversal with symmetric vector by parity of the selected group subset. Thus its alternating rank is exactly2eta. For V=im B=K^perp, the radical of M restricted to V has dimension dim K−2eta, giving

    rank D = 2 rank B−450+2eta = 2g−2epsilon+2eta,
    rank_F2 C =1280+2g−2epsilon+2eta.

In particular the first hidden binary correction is completely controlled by group rank and existence/parity of one transversal fiber. The rank of C² on generalized zero is rank(G^T(I+J)G), which controls size-three Jordan blocks. This reduces the remaining mod2 problem to the actual group code, not spectral multiplicity alone.

## The complete local 3-adic Smith conclusion
At prime3, W rows are independent and their Gram112 I is a unit; they span the rational kernel of C as an integral direct orthogonal summand over Z_3. The all-ones exterior vector has norm2800 unit and is orthogonal to W, with C eigenvalue48 of valuation1. On its orthogonal complement after also deleting ker C, remaining eigenvalues7,−2,−8 all 3-adic units, so restriction invertible over Z_3 (determinant unit). Therefore actual Smith type of C at3 is 225 zeros, ONE factor of valuation1, and 2574 unit factors. In particular mod3 kernel dimension226, exactly span of signed mate differences and the constant vector. It is not merely the zero eigenvalue multiplicity in characteristic zero. Nothing comparable is assumed for 2 or7, where saturation differs.

GC and W share the binary shadow G=W mod2, whereas at3 W gives a saturated kernel. This is a literal 2-to-3 register transition, conditional on the matching geometry.

## Atlas roots
- [Frobenius Ferrers rank increments](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-orbit-frobenius-rank-ferrers-degree.md): rank strata rather than one determinant.
- [Bott nonfree hole](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bott-free-pairwise-helly-and-first-nonfree-hole.md): joint sign selection hidden after pairwise cancellation.
- [Second blind CRT support](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-margin-blind-second-support-and-parity-gap.md): physical support minimum for a vanished marginal.

Gauss's matrix Smith actual invariant versus independent geometric factor distinction is exactly relevant here; the extra transversal relation cannot be inferred from the unsigned group Gram. Saturated matching and Moore57 remain open.
