# 055: Literature cross-check and exact low-rank Gram-defect case of the maximum-diamond conjecture

Scope: [000055-lpn-to-lwe](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000055-lpn-to-lwe) is cryptographic; manifest only inspected. Independent tournament spectral proof.

## Identification with a published open target
The 4-vertex conference configurations counted in [049](https://github.com/eliottcassidy2000/math/commit/e8a33a73ac8daf6edffec6fa250ffcb67b96d27f) are precisely the diamonds in Belkouche, Boussaïria, Lakhlifi and Zaidi, [Matricial characterization of tournaments with maximum number of diamonds](https://arxiv.org/abs/1906.04672), 2019. Their Proposition 3 gives the Gram deficit identity (our variance interpretation is the switch-law reformulation), Theorems 10 and 11 characterize the odd 3 mod4 and even 2 mod4 extrema, and Conjecture 17 asks whether for n≡1 mod4,
K(n)≤(n+3)(n−1)(n−2)(n−3)/96.
Our finite order13 certificate 053 and smaller order census verify this exact conjectured value in orders5,9,13 independently. The general conjecture is not proved here. Their Question 15 asks for infinitely many non-standard optimum characteristic polynomials at n≡2 mod4; our n10 pentagon class has polynomial (x²+9)(x⁴+18x²+61)^2, neither of their two standard forms. A finite example alone does not answer their infinite-family question.

## New exact low-rank case of Conjecture 17
Let n=4t+1, t>=1. Put the tournament in canonical equal-outdegree-parity gauge and write G=A^TA=(n−2)I+J−4H, H symmetric integral, diagonal0. Define E=G−(n−2)I=J−4H. If rank(H)≤3 then the conjectured value is attained EXACTLY (not just bounded above). Consequently any counterexample must have rank(H)≥4. More generally let rank E=1+2h; then the defect budget satisfies
e(H)=Σ_{i<j}(2H_ij²−H_ij) ≥ (n−1)(n−1−2h)/(8h).

### Proof
Real skew A has paired nonzero squared singular values. Its odd-dimensional kernel has odd dimension. Therefore E has the eigenvalue −(n−2) at least once; other eigenvalues of E, except for one such copy, occur with even multiplicities. Its zero eigenvalue also has even multiplicity, because n−2>0 and nonzero squared singular values have even multiplicities. Thus rank E=1+2h, h integer. Since tr E=n (all diagonals1), the h remaining nonzero eigenvalue pairs have values z_j satisfying Σ z_j=n−1. In particular h>=1. The spectrum yields tr E²=(n−2)²+2Σ z_j²≥(n−2)²+2(n−1)²/h. Meanwhile its entries give tr E²=n²+16e(H). Subtract to obtain the bound.

If rank H≤3 then rank E≤4, hence odd rank and trace force h=1. The two remaining eigenvalues are each n−1; the trace-square inequality is equality. Thus e(H)=(n−1)(n−3)/8=2t²−t, which by the variance deficit is exactly the published conjectured K value. This is an actual rank certificate of equality using only odd-order skew pairing and constant diagonal.

In particular all conference-plus-source constructions (H a weighted star, rank≤2) fall under this certificate; it explains their three exceptional eigenvalues without needing the weights to be uniform. More generally rank2 or3 defect configurations, whenever realized by tournaments, have the same diamond count. The four-clique defect of 048 can have much higher rank, so this is a genuinely different sufficient equality class. For high-rank defects the bound becomes weaker, and no general proof follows.

## Dictionary
The prior 1,1,1,5 tetrahedral switch statistic is exactly the published diamond problem, not a separate conjecture. The user's staircase simplex extension, rank-one CRT wall and spectral parity all contribute to the rank certificate. The peer's folded-cycle and extremal Gram work also motivates the nonstandard pentagon polynomial. This records external priority accurately and isolates an original low-rank subcase.
