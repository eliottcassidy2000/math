# Exact projective stability and pencil deficit in diagonal matrix peeling

Cycle 55/223. [Source 211](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000211-partition-rank-vs-analytic-rank) illustrates rank peeling by diagonal linear forms. This note classifies its sharp projective stability in the diagonal case, not the general partition-rank theorem.

Let q be any finite field size, d≥2. Index projective nonzero linear-form directions v in F_q^d by their multiplicities w_v≥0 (integer or real weights), total N. At projective x define rank profile R_x=Σ_(v·x≠0)w_v, maximum R. Put P=(q^d−1)/(q−1), μ=q^(d−1)N/P, δ=R−μ≥0.

## Theorem
The exact identities and bounds are
`Σ_x(R_x−μ)^2=q^(d−2)Σ_v(w_v−N/P)^2`,

`N/P−[(q^(d−1)−1)/((q−1)q^(d−2))]δ ≤ w_v ≤ N/P+qδ.`

In particular R≥μ, with equality iff all direction multiplicities equal. This is the sharp finite-dimensional bound on the gap between generic rank N and maximum base-field rank R in this diagonal family. Equality instances are exactly constant multiplicities (integral if N divisible by P).

At any maximizing x, let S_y count surviving diagonal entries after peeling all those nonzero at x, evaluated at y. For y independent of x,

    R−q S_y = Σ_[z]∈P(span(x,y)) (R−R_z).

This is the exact nonnegative pencil deficit, hence S_y≤R/q, equality iff every point on that pencil attains maximum rank. At dependent y the residual is zero. Saturation for every nontrivial pencil through one maximizing x holds iff the original direction weights are all equal.

## Proof
Let A be the square 0/1 matrix indexed by projective x,v with entry [v·x≠0]. Each row and column has q^(d−1) ones. Two distinct rows have (q−1)q^(d−2) common ones: requiring both of two independent linear functionals nonzero gives (q−1)^2 q^(d−2) vectors, and divide by q−1 projective scalar representatives. Consequently AA^T=q^(d−2)I+(q−1)q^(d−2)J, where J is all ones. The same holds for A^T A. On zero-sum spaces A thus scales Euclidean norm by q^((d−2)/2). Since R_vector=Aw, this proves the exact variance identity and equality characterization. The inverse on the zero-sum space is q^(−(d−2))A^T. Every component of R_vector−μ1 is at most δ and its sum is zero. Summing over the q^(d−1) positions of a column gives its upper bound, and summing over the complementary P−q^(d−1) positions gives its lower bound after changing sign. Multiply by q^(−(d−2)) as claimed. Also, for example, Σ(w_v−N/P)^2≤P μ δ /q^(d−2) follows from R_x²≤R R_x and the exact variance identity.

For the pencil formula, each diagonal form nonzero on span(x,y) contributes to exactly q of its q+1 projective points, while a form zero on that span contributes nothing. The total weight of forms nonzero there is R+S_y, by splitting those nonzero at x and those zero at x but nonzero at y. Hence Σ_pencil R_z=q(R+S_y), giving the displayed identity. If all pencils through x saturate every z is a maximizer, so δ=0 and incidence invertibility gives uniform weights. Conversely uniform weights saturate every pencil. Repeating dimension reduction from uniform weights, each independent witness reduces the surviving projective direction space by one dimension, with the max rank dividing by q at every nonzero stage. For d=3 the literal uniform projective triples (generic rank, first max, residual max) are (7,4,2) at q2, (13,9,3) at q3 and (31,25,5) at q5, with final residual 1. The Fano 7 and projective 31 thus have an exact geometric explanation in this model.

## Three historical roots
- [March Fano matroid Fibonacci bridge](https://github.com/eliottcassidy2000/math/commit/86829f7d4168e7e56ef492bfd87c0093e182f640): the Fano incidence actually gives the first sharp peeling profile, not just a numerical correspondence.
- [March path/star tournament incidence Gram](https://github.com/eliottcassidy2000/math/commit/aa94cb5137dfb59c4b3eb23c2e9225d22a3ca809): an incidence-Gram identity recovers variance; ours is invertible on the centered projective directions and recovers each hidden multiplicity.
- [July nested rank-one LRC peeling](https://github.com/eliottcassidy2000/math/commit/4f9b315d6dff0825bef7e28d40a187941288554f): preserve the exact defect payment at each peel instead of only an asymptotic residual.
Peer Euclid's self-dual odd-cycle Burnside section likewise decomposes an actual invariant rather than attributing counts to an arbitrary finite field size. No claim in the general nondiagonal matrix case beyond the source theorem, nor a proof of an open LRC or tournament conjecture.
