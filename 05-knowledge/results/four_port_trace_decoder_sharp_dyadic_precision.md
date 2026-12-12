# The four-port arrow decoder has a sharp dyadic threshold

[The marked four-port construction](https://github.com/eliottcassidy2000/abstract-structures/commit/8605869ba43f06bd3f8ba29dff86eeba0dbca012) produces the differential fourth trace D_S(x,y)=64 x^T S y, where S is an odd regular signed tournament and x,y are sign vectors of sum 1. Its exact least power-of-two modulus for universal recovery is **1024=4^5**. Modulo 512 the entire differential bank is identical for all regular tournaments of the same order. The result concerns this differential bank, not the two individual raw traces or arbitrary higher words.

Let n=2m+1≥3. Write x=1−2 1_A and y=1−2 1_B with m-subsets A,B. Since S1=0 and 1^TS=0,
    D_S(x,y)=256 · 1_A^T S 1_B.
Modulo 2 the cut sum on the right is m²−|A∩B|, because all off-diagonal signs are 1 and the diagonal is zero. Hence the differential mod 512 is entirely fixed by the marked fans, not by S.

For two named regular boards S,S_0, put H=(S−S_0)/2 mod 2. The matrix H is symmetric with zero diagonal (alternating in characteristic two), and H1=0 since the two integer row sums vanish. The differential difference mod 1024 is exactly
    512 · 1_A^T H 1_B.
On V=F₂^n/span(1), the classes of the m-subset indicators span V. To see it, for any i≠j compare two m-subsets differing by the swap i↔j, which yields e_i+e_j. These generate the even-sum hyperplane. Its image in V is all of V because n is odd, so 1 is odd-sum and splits off. Thus choose n−1 such subsets whose classes form a basis. The bilinear pairing on the unordered basis pairs is exactly the full alternating form H on V. This recovers every entry of H. Each off-diagonal entry of H says whether the corresponding arc was reversed relative to the named reference S_0, and hence recovers S itself. The same chosen basis works for every regular S at that order; at most binom(n−1,2) differential reads suffice.

This is also the full dimension of the linear ambient difference model: an alternating form on V has binom(n−1,2) independent bits. The actual tournament differences span it, because reversing a directed triangle preserves regularity, and any given named triple is realized cyclically in some relabeling of one regular board. The resulting triangle vectors generate the binary zero-row-sum cycle space of the complete graph. This does not claim a sharp lower bound for adaptive nonlinear reconstruction on the smaller set of valid boards, only the exact modulus obstruction and the optimal dimension for linear ambient recovery.

The two-port spectra can miss all the arrows, and the full four-port differential can recover them; at the dyadic intermediate level it matters whether the congruence is modulo 512 or the next power of two. This is a finite arithmetic gluing test, not a global shtuka construction.
