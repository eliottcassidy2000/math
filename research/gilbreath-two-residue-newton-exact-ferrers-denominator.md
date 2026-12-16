# Exact two-residue Newton obstruction: the Ferrers rectangle controls the denominator

Fix a prime p and a nonzero residue u modulo p. Let A,B be integer-polynomial jets and compare A(z^p) with z^u B(z^p) at z=1. We ask for agreement through grade L inclusive with common constant value n. For u take any integer representative prime to p. The exact possible constants in this **relaxed signed-coefficient problem** are
\[
 n\in p^e\mathbb Z,\qquad
 e=\left\lceil\frac L2\right\rceil+v_p\left(\frac{L!}{\lfloor L/2\rfloor!}\right).
\]
This is necessary for two distinct-site lists lying wholly in different residue classes, but sufficiency in the statement concerns arbitrary integer coefficients, not distinct positive-site lists.

For p=3 and L=5, the formula recovers the [septic note's factor 81](https://github.com/eliottcassidy2000/math/blob/4f96dccf726c53ade9008387bcc744d51e49a515/research/gilbreath-ternary-septic-cost-fifty-six.md). It gives a general obstruction: for grade 2k+1, k≥2, the 2·3^k phase lower bound cannot be attained. Equality would put 3^k sites per side in two pure residues; taking L=2k forces a factor of 3 in addition to 3^k, since the interval (k,2k] contains a multiple of three. The flip minimum is therefore at least 2·3^k+2 at every such odd grade. At grade nine the relaxed pure classes already require 243 per side, hence an actual ninth-grade payment prime to three requires at least 164 flips. This does not construct a 164-flip switch.

## Toeplitz presentation and its index

Change variables to t=z^p−1. Then the condition is that the first L coefficients of (1+t)^(u/p)·B(1+t), beyond its constant, be integers. The relevant matrix T has rows i=1,…,L and columns j=0,…,L−1 with entry binom(u/p,i−j). The omitted coefficient B_L only contributes an integer. Those binomial coefficients have no denominators away from p: x=u/p is integral in every other prime-adic ring and the binomial polynomial maps that ring into itself by continuity and evaluation on the dense rational integers.

In Q_p^L add the column lattice to Z_p^L. Let W_0 include all columns and W_1 exclude the column j=0. The image of that column in W_0/W_1 generates this cyclic quotient. If I_b denotes the base-p logarithm of [W_b:Z_p^L], then its order is p^(I_0−I_1), exactly the order of the coefficient n in the congruence. This also suffices over the integers: the remaining local coefficients can be replaced by integer representatives at a precision killing all denominators. The maximal minors after adjoining identity columns reduce to arbitrary square minors of T; hence I_b is the largest negative valuation of a square minor.

## Why a rectangle is extremal

A j×j minor, with both selected row and column indices listed in decreasing order, is a specialization of a skew Schur polynomial. Indeed the binomial entries are the specialized elementary symmetric functions in the dual Jacobi–Trudi formula. If the smallest chosen column is c, put shift=c+j in the partition coordinates R_i+i−shift and C_i+i−shift (these are the conjugate coordinates). If the outer partition fails to contain the inner, the minor is zero. Otherwise every ordinary shape in the integral Littlewood–Richardson expansion lies in the outer shape, which itself fits a j-by-(L+1−b−j) rectangle (possibly transposed). For these classical identities see [Morales–Pak–Panova, Hook formulas for skew shapes](https://www.math.ucla.edu/~pak/papers/excited.pdf); for the [polynomial hook–content specialization](https://pmc.ncbi.nlm.nih.gov/articles/PMC8921180/) use equation 2.5. At the fractional alphabet value u/p each content factor has valuation −1, so the negative valuation of a shape ν is its area plus the sum of hook valuations. Specialization at rational u/p is justified by polynomial continuation from integral alphabet sizes.

Here is the useful extremal step. For a partition with at most s rows and row length at most k, its s distinct beta numbers β_i=ν_i+s−i lie in [0,k+s−1]. Its hooks in row i are β_i−x for the integers x<β_i outside the beta set. For example the column j in that row corresponds to x=s+j−ν'_j−1; those x increase, avoid all beta numbers and count out exactly the vacant sites below β_i. For any Q=p^ℓ the number of hooks divisible by Q is
\[
 \sum_i \lfloor\beta_i/Q\rfloor-\sum_{c\bmod Q}\binom{n_c}{2},
\]
where n_c counts occupied beta positions in residue c. Given the counts, use the top n_c vanishing-slot levels in that residue, whose top available level is U_c=floor((k+s−1−c)/Q). Its contribution is n_c U_c−n_c(n_c−1). These are concave functions of the counts. The top s consecutive beta positions distribute the counts with discrepancies at most one, and whenever one residue gets one more than another its U_c is at least the other's. Thus moving a position between any two residues cannot increase the sum: the loss at a nonempty source is U_c−2(n_c−1), the gain at a nonfull destination is U_d−2n_d, and the first is at least the second. Concavity makes this a global maximum. This holds for every Q simultaneously. The full rectangle is therefore maximal both for area and for total hook valuation.

The rectangle itself is a minor: take the bottom j rows and the leftmost j columns. There is then no skew subtraction. Its negative valuation is exactly its area plus the hook valuations. Therefore
\[
 I_b=\max_{s+k=L+1-b}\left(sk+v_p(H(s,k))\right),\qquad
 H(s,k)=\prod_{j=0}^{s-1}(k+j)!/j!.
\]
The empty minor is allowed. For k≥s+2, replacing (s,k) by (s+1,k−1) increases area and multiplies H by (k−1)!/s!, a positive integer. Thus the balanced rectangle is optimal. Subtract the two balanced-rectangle values; the area increases by ceil(L/2), and the hook ratio is L!/floor(L/2)!. This proves the formula.

The positive coefficient and distinct-physical-site constraints remain separate. Neither this index nor the phase lower bound asserts prime-gap realization.
