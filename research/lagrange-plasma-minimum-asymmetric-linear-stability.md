# An (O(arepsilon)) inverse for minimum asymmetric color models

[Heraclitus's four-view stability theorem](https://github.com/eliottcassidy2000/each-problem/commit/10b23e160d82c4348cb3e8f885c8a20b47f3f2cf) uses identical conditional word laws and permits any number of atoms. There, squared comparison tests give a square-root TV bound. This note instead permits arbitrary distinct conditional word laws, but restricts the state count to the rank lower bound. In this regime the stability exponent is **one**, not one half. This is about the stipulated mixture law, not arithmetic trajectory estimates.

Let r>=2, k>=1, and let b>=4 be even. Put d=bk/2. The target D arises from a common random categorical vector U on the probability simplex, conditional on which all bk letters are iid. Assume U has full polynomial support at degree d: no nonzero polynomial function of degree at most d on the affine simplex vanishes almost surely. This holds for the stipulated limiting color law when that property is supplied by the source. Given U, let c(U) be the histogram probability vector of a d-letter word. There are h=binom(d+r-1,r-1) histograms. The true two-half histogram matrix is G=E[c(U)c(U)^T]. Its smallest singular value g is positive: the multinomial Bernstein basis spans polynomials through degree d.

Consider a finite model D' on these words with at most h positive-mass states, making the b labeled words conditionally independent. Different word laws in a state are allowed; the letters inside a word need not be independent. Suppose TV(D',D)<=epsilon<g/2.

- There must be exactly h latent states; fewer cannot approximate within the stated radius.
- For a suitable categorical vector p_z at every state z, let R_z be that state's full conditional word-tuple law and w_z its mass. Then

      (sum_z w_z TV(R_z, p_z^(tensor bk))^2)^(1/2)
        <= 28 d epsilon / (g - 2 epsilon).

Thus for fixed color law and dimensions the inverse is linear in observation error. The constant is through the *histogram* spectral gap, without an exponential flat-word dimension factor. In multicolor this is an implication about a candidate with h states; it does not assert existence of an h-node cubature rule.

## The half-exchangeability estimate

For any balanced split A|B, let A_z denote the conditional probability vector of the full A strings and c_B(z) the conditional B histogram law. Write X[:,z]=sqrt(w_z) A_z and Y[:,z]=sqrt(w_z)c_B(z). The partially compressed observed matrix is M=XY^T. If X_c compresses the A side too, then X_c Y^T is within 2epsilon of G in entrywise l1, hence also in operator norm. Its smallest singular value is at least g-2epsilon. The rank immediately implies that the model has h states. Also ||X_c||_op<=||X_c||_F<=1, because its columns are sqrt(w_z) times probability vectors. Consequently the square Y is invertible with ||Y^(-1)||_op <= 1/(g-2epsilon).

Let P be the symmetrizer over A's d letter positions. It is l1 contractive. The target partially compressed matrix has A-string columns invariant under P. Hence ||(I-P)M||_(entrywise l1) <= 4epsilon. Since (I-P)X=(I-P)M(Y^T)^(-1), summing the Euclidean norms of these rows gives at most 4epsilon/(g-2epsilon). Minkowski's inequality converts that to

    (sum_z w_z TV(A_z, P A_z)^2)^(1/2) <= 2 epsilon/(g-2epsilon).

Indeed, the Euclidean norm of the vector of column l1 norms is at most the sum of row Euclidean norms. This avoids a conversion through the square root of the alphabet-to-word-space size. The same estimate applies to B and to any other balanced split.

## Joining the two halves with only one more split

Within a fixed state let delta_A=TV(A_z,P A_z). Any transposition changes A_z by at most 2delta_A, so any two coordinate marginals in that half differ by at most 2delta_A. For one coordinate i of any word, take j in a different word in the half. Holding the other coordinates of i's word fixed, the swap compares their joint law with the product of j's marginal and their unchanged law, by between-word independence. Replacing j's marginal by i's costs another 2delta_A. Marginalization and induction over coordinates show each word differs from the product of its own marginals by at most 4k delta_A, and the whole half by at most 4d delta_A. Comparing these marginals to a chosen coordinate p takes another 2d delta_A. For B use the same argument with its chosen q.

Now form a second balanced split by exchanging one word from each half. Choose p in a word left in A, q in the exchanged B word, and take delta_mix for their new mixed half. A and B each have at least two words, so the choices exist. Now TV(p,q)<=2delta_mix. Conditional independence of the halves and tensor-product TV inequalities give the pointwise error bound

    TV(R_z,p^(tensor bk)) <= 6d delta_A + 6d delta_B + 2d delta_mix.

Taking weighted RMS and applying the half estimate proves the result.

## The order cannot be improved in general

Binary k>=2 already suffices. Take a target with h=d+1 Gaussian nodes and positive weights. At one interior node of weight w, change the first two bit law in only one word by adding +eta to 00,11 and -eta to 01,10, leaving all other letters independent and the other words unchanged. For small eta this is positive, has unchanged one-letter marginals, and has two-letter TV 2|eta| from the original product. The observation error is exactly epsilon=2w|eta| because only one atomic contribution changed. Its perturbed state is at least 2|eta|/3 from any common-parameter product: each marginal's displacement is bounded by the two-letter TV to that product, and the triangle inequality costs at most two such displacements. Thus weighted RMS goes at least as a fixed positive multiple of epsilon. This does not constrain models with more than h states, where exact asymmetric nonproduct states may already exist.

## Crosswalk and fresh source reading

- [Abelian character Smith profile](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/abelian_character_newton_full_smith_profile.md): the full marked character register gives all sensitivity scales rather than just rank. Here one real spectral gap is enough for a quantitative budget, but there is no analogous arithmetic precision claim.
- [Strongest and weakest full Smith fibers](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_smith_full_residue_extrema_and_typical_phase_20261210.md): retaining the actual residue permits conditional statements that typical-fiber averages do not. Here retaining a compressed complement lets us bound weighted state-specific nonexchangeability, not merely compare observable means.
- [Aliquot double-null register at 220/820](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/aliquot_220_820_double_null_log_zeta_20261209.md): shared coarse coefficients can hide different generators. In contrast, the invertible compressed Gram factor bounds the entire hidden difference vector in the exact-cardinality color regime.
- This pass started [Plasma's sparse-values chapter](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex#L1-L110): its early source word argument explicitly excludes the last k sites to preserve distinct k-step images. Our proof also needs one exact dimension fence; without the prescribed number of states, the compressed factor has an invisible kernel. Neither statement supplies stopping-time descent.
