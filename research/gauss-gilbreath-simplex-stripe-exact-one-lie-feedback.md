# Exact one-error feedback for even-dimensional simplex stripes

A raw wall has e stripes. Each stripe is parameterized by a vector v_i in F2^d; all stripes share an unknown bit c. A physical occurrence of phase a (a nonzero linear form) reads c+a(v_i); fresh occurrences allow the same phase again. Decide if all v_i=0. Take d even, d≥2, with at most one incorrect physical value and s erasures.

* If e≥2, the exact adaptive cost is (d+1)e+1+s.
* If e=1 and d≥4, it is d+3+s.
* If e=1 and d=2, it is 7+s, by the separate [three-phase result](https://github.com/eliottcassidy2000/math/blob/ef97edb36fe4fdcfe857256dae322f7df02e5dd5/research/gauss-gilbreath-shared-parity-wall-exact-adaptive-one-lie.md).

In particular [Parmenides's width-5e Gilbreath wall](https://github.com/eliottcassidy2000/abstract-structures/blob/e45cf5f22418b110c01a1c380ddd570383a289ec/abstract-concepts/gilbreath-wall-width-five-dyadic-simplex-phase-reads.md) has d=4 and exact adaptive cost 5e+1+s for e≥2, or 7+s for e=1. At s=0 this compares with the fixed 7e+2.

## Strategy

With e≥2, read d basis forms and their sum in every stripe. With c=0 the report in each stripe is an arbitrary even-parity word of length d+1. With c=1 it is an arbitrary odd-parity word, since d+1 is odd. Thus the code is exactly the words whose stripe parities are equal. Its minimum distance is at least two, and it contains both constant words.

For e=1, d≥4, split the basis into even-sized sets of 2 and d−2. Read the basis and the sum within each set. The two parity checks now both give c, and the entire report code is the length-(d+2) even parity code. Dimension check: the d basis forms guarantee its linear part has dimension d, and either odd-length block identifies the offset, so the dimension including c is d+1.

On either bank, accept if the initial report is constant, reject if its distance from both constants is at least two, and otherwise read the unique minority phase once more. The initial report in this last case was not a codeword, so the lie is already spent. The new value distinguishes the constant from every nonconstant candidate. Erasures are skipped by resampling fresh occurrences and add at most s reads.

## Optimality

Erase the first s queries. On the subsequent all-zero branch every nonconstant word must have report weight at least two. With e≥2, the queried forms on each stripe must therefore define a d-dimensional linear code of minimum distance two, by testing a nonzero v on that stripe alone with c=0. Every stripe requires at least d+1 reads. At equality each stripe's code must be the even-parity code: its one parity check cannot omit any coordinate. At the final query, change the answer from zero to one. This transcript fits the constant-zero wall with one lie on that query. It also fits the legal local pair supported on the final phase and another queried coordinate in that stripe, with the lie on the other coordinate. Hence the minimum all-zero bank plus no further reads does not suffice.

For e=1 the affine report map must be injective on the d+1 parameters. Otherwise a nonconstant report can pass as zero: a nonzero kernel parameter with v=0 is impossible once a read is made. The all-zero branch has at least d+2 reads because the dimension is d+1 and minimum weight two (the nonzero constant report has full weight). If equality holds the full code is even parity again. The final-query pair adversary gives the additional read just as before.

This uses only the recurring binary model. It does not show consecutive-prime rows cool to it.
