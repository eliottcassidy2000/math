# 000124 — named principal-angle registers and projection defects

**Cycle 165/223, source manifest a9d52cd52f439085d5bcb306a8c318cd258878e9.** Scope: elementary finite-probability/Hilbert-space geometry, not a cryptographic construction or security claim.

## Source and extraction

Read the [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000124-ot-or-bob-estimates-alice/README.md) and the opening projection argument in [estimate.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000124-ot-or-bob-estimates-alice/tex/estimate.tex). The mathematical move is an orthogonal estimate f followed by another orthogonal estimate g: squared norms differ by the squared residual. The scalar Cauchy–Schwarz bound discards which directions of the original estimate survive. Here is an exact multiple-direction replacement; this is not an extension of the computational cryptographic dichotomy. Other sections and formal proofs are not certified reviewed.

## The named projection theorem

Let U,V be finite-dimensional real subspaces of a Hilbert space. Let E,F be isometric column frames for them and K=E*F. Then:
- K is a contraction; its singular values s_i are cosines of principal angles.
- In U coordinates, one U→V→U round is KK*. After r rounds, the loss on a unit principal vector is 1−s_i^(4r) in squared norm. In particular the multiplicity of eigenvalue one is exactly dim(U intersect V). Proof: equality in each orthogonal projection norm occurs precisely for a vector already in that subspace.
- For equal dimensions d, the minimum squared frame mismatch over orthogonal matching Q is 2d−2 sum s_i. Expand the square and maximize tr(KQ) by singular-value decomposition.
- For independent copies, tensor the frames; singular values are all products, so dim intersection becomes its r-th power and squared Frobenius mass becomes (sum s_i²)^r. The total normalized squared round-trip survival, averaged on an orthonormal frame, is (sum s_i^4/d)^r.

The trace score alone can be misleading: diag(1,0) and diag(1/2,1/2) both have nuclear mass one, but the former has one perfectly retained direction and the latter none. The squared score alone also fails: diag(1,0) and diag(1/sqrt(2),1/sqrt(2)) both have squared mass one. Their r-round squared survival totals are 1 and 2^(1−2r), respectively.

## Exact probabilistic realization and residual budget

Let X,Y be real random vectors, T a finite observation, and define μ=E[X|T], ν=E[Y|T]. Let B=E[μμ*], A=E[νν*], C=E[XY*], and C0=E[μν*]. Whiten on the supports of A and B. The functions B^(-1/2) μ and A^(-1/2) ν are orthonormal coordinate frames in L²(T). Thus B^(-1/2) C0 A^(-1/2) is precisely K above. Under conditional independence C=C0. Conversely every finite rectangular contraction occurs as such a normalized C0 even using sign-valued X,Y: take its singular-value coordinates, independent uniform signs U_i,V_i, set μ_i=cU_i and ν_i=c(s_i U_i+sqrt(1−s_i²)V_i) with c≤1/sqrt(2). Pad extra coordinates with independent signs. Orthogonally rotate the frames as desired, reducing the positive scale c to keep each coordinate within [−1,1]. Draw X and Y independently conditioned on those means. This proves realizability, including zero and unit singular values.

If ||X||₂,||Y||₂≤1, write R=C−C0. For conditional laws P and Q equal to their product of marginals, R is the average of the signed expectation difference of XY*. Since ||xy*||_*≤1, triangle inequality yields ||R||_* ≤ 2 E TV(P,Q). Pinsker and Jensen now prove I(X;Y|T)≥||R||_*²/2 (natural logarithms). Singular-value perturbation gives sum_i (s_i(C)−s_i(C0))_+≤||R||_*; therefore this sum squared divided by two is also a lower bound for conditional mutual information. This is an unwhitened bound: poorly conditioned whitening can amplify errors. In particular retaining a named singular-direction budget is stronger than comparing just a scalar correlation; cancellations between directions cannot erase the nuclear residual price. The factor 1/2 is asymptotically sharp in dimension one: symmetric signs with correlation epsilon have R=epsilon and mutual information = epsilon²/2+O(epsilon⁴).

## Three archived roots and one peer thread

- [March 12 S59c](https://github.com/eliottcassidy2000/math/commit/a905075c54a72dd9fe5634a59099967fedb3515c) separates fixed cosine and varying sine for circulant tournament chords. Their Fourier Gram is exactly the kind of named frame for which the whitened K tests whether two different banks retain the same spans, rather than just the same quadratic aggregate.
- [March 14 S71n path/star incidence](https://github.com/eliottcassidy2000/math/commit/aa94cb5137dfb59c4b3eb23c2e9225d22a3ca809): compare incidence-column spans to higher Walsh-coefficient spans. A scalar diagonal of a squared Gram does not certify equal subspaces: the example above shows why the unit principal-angle count is the correct replacement.
- [July 31 factorial-moment correction](https://github.com/eliottcassidy2000/math/commit/514fa8d1bdd760727d3f79a731954e92b77edaba): positivity reduces first complex moment constraints to orthogonal equinormal real vectors. Measuring that pair against a chosen named moment subspace gives an exact projection loss, without claiming higher moments vanish.
- [Lagrange's orthogonal three-short wheel sieve](https://github.com/eliottcassidy2000/math/commit/81dc08534a2c9cd6674c37eeaf27894c13b756c1): the independent model uses orthogonal squarefree tests. For two separate independent-family truncations, their common test directions are precisely unit principal angles; for dependent prime data the Gram defect, not just the retained squared mass, must be controlled. This suggests a concrete statistic for comparing wheel panels, not a proof that they certify consecutive-prime adjacency.

Open: a prime-specific bound on the residual between different named wheel test families; Chan–Pak requires a route from incidence/Hamilton information to named path counts. No conjecture is declared solved.
