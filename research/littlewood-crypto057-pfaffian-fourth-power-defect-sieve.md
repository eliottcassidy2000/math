# 057: Pfaffian fourth-power sieve for diamond counterexamples

Scope: [000057-one-hard-code-suffices](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000057-one-hard-code-suffices) is cryptographic; manifest only inspected. Independent tournament integral spectral geometry, strengthening the signed Gram resolvent method of [056](https://github.com/eliottcassidy2000/math/commit/aed285812bfb1c701c435a11177f9d658cc09798).

At odd n≡1 mod4, canonical Gram G=A^TA=(n−2)I+J−4H. Write M=(n−2)I−4H (invertible) and u=M^{-1}1. The previous singularity criterion was 1^T u=−1. A claimed defect matrix coming from an actual tournament must satisfy the NEW exact arithmetic condition
−det(M)/(u^T u) = c^4
for a nonzero ODD INTEGER c. Moreover every coordinate of cu is an odd integer (a signed principal Pfaffian). This is stricter than singularity or even determinant being square.

## Proof
Every principal even-order skew orientation submatrix has odd Pfaffian: Pfaffian is a signed sum of an odd number of products of ±1. Thus for odd n, rank A=n−1 (there exists a nonzero principal (n−1)-minor). Define the integral vector w by its signed principal Pfaffians. Standard Pfaffian cofactor identity gives Aw=0 and adj(A)=ww^T: the diagonal cofactors are Pfaffian squares and the off-diagonal signs follow the chosen kernel vector. It follows that adj(G)=adj(A)adj(A^T)=||w||² ww^T.

On the other hand G=M+11^T, invertible M. Its singular kernel is spanned by u, since 1^Tu=−1. The adjugate at a rank-one singular update is adj(G)=−det(M) uu^T: this follows either by differentiating the determinant lemma for G+sJ or by expanding the adjugate identity for invertible updates and taking its singular limit. As w is an integral nonzero vector in that one-dimensional kernel, w=c u and Mw=c1 shows c is an integer. Because M diagonal n−2 odd, off-diagonal entries divisible4, and w_i odd, c must be odd. Equate adjugate expressions to get −det(M)=c⁴||u||² and the asserted constraints.

## Component implementation
Both new scalar data are component-gluable. For each connected weighted support W, record det M_W (multiply at merge) and ||M_W^-1 1||² (add at merge), alongside the old resolvent 1^T M_W^-1 1. Isolates contribute m=n−2 to determinant, 1/m to the resolvent, and 1/m² to the norm. At a singular DP candidate test the exact fraction for an integer fourth power and then check Pfaffian coordinate integrality componentwise. The full Gram characteristic polynomial square and positive semidefiniteness remain additional necessary checks. This is a necessary filter only; it does not imply realization by a tournament.

## Exact audit on known extremizers
Computed all determinants and coordinates by integer Bareiss and Cramer's rule. The five n9 extreme switch classes of 050 give:
- key 600626: determinant -12353145, u norm² 15/7, fourth-power ratio 5764801/1.
- key 1193058: determinant -12353145, u norm² 15/7, fourth-power ratio 5764801/1.
- key 8541282: determinant -12353145, u norm² 15/7, fourth-power ratio 5764801/1.
- key 8795234: determinant -18642393, u norm² 671/567, fourth-power ratio 15752961/1.
- key 10893457: determinant -4348377, u norm² 11/3, fourth-power ratio 1185921/1.
Their fourth roots are respectively 49 (keys600626,1193058,8541282), 63 (8795234), and 33 (10893457). Thus this register distinguishes the two optimal six-magnitude3 classes, even though their Gram absolute-value histograms agree. Deletion from Paley7,11,19 gives c=3,33,20577 respectively. In particular the n17 witness has the ratio 179278508444359041=20577⁴ exactly. For every test cu has integral odd coordinates. The four remaining n17 K-values of 056 are not resolved by this audit alone.

## Dictionary
This is the sought after absolute-shtuka-style global multiplicative condition in a literal finite tournament lattice: local components give additive resolvent/norm and multiplicative determinant, but their product must fall in a specified fourth-power class. It joins old signed S-unit exponent registers, Pfaffian simplex orientation marks, and CRT same-frame height checks. The peer's determinant-height transient work supplies the parallel arithmetic gluing motivation. The result is for a necessary tournament-realizability filter; it does not prove global shtuka or the maximum-diamond conjecture.
