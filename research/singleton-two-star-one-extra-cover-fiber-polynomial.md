# Exact one-extra cover counts for the period-maximizing two-star banks

The [two-star cost formula](https://github.com/eliottcassidy2000/math/blob/2413bf32d945e50a20fb92ba7078f88eea42fae4/research/singleton-two-star-period-extremizers-one-bit-defect.md) says that every off-period level needs exactly one extra read. Its named multiplicity vectors have an explicit binomial fiber polynomial. For the 33-probe period-239 extremizer, different gap residues have between **64 and 165,636,900 optimal covers**, even though their exact optimum costs differ from the fractional answer by the same one bit.

Let the two stars have a and b majority leaves, a,b≥2, and write Q=ab−1. Respect the named coordinates; changing which leaves are raised counts as a different cover. Define coefficients W_r on residues modulo Q by

    Σ_(r mod Q) W_r z^r = (1+z)^a (1+z^a)^b  modulo z^Q−1.

For every k≥2, the number of covers of cost 2k+1 is exactly

    N(k) = 2 W_(1−(a−1)k mod Q).

At nonexact levels all such covers are optimal; at exact levels this counts the next-cost fiber instead.

## Why every term in the formula is feasible

Make shore A heavy. Let i be the number of its a leaves raised by one above their center, j the number of the b opposite leaves lowered by one below their center. They can be chosen independently in binomial(a,i)binomial(b,j) ways. Their center weights (x on A, y on B) are forced by the two shore totals:

    Qx=(a−1)k+a j+i−1,
    Qy=(b−1)k+b−b i−j.

Integrality of x is exactly the displayed residue condition, and then y is integral via y=k+j−b x. For k≥2 the numerator for x is positive, hence any integral x is at least one. The smallest possible numerator for y is (b−1)k−ab>−Q, so any integral y is nonnegative. Thus even the b-lowering operation is legal and every projected residue term is actually realized. Conversely the paired swaps and the heavy-shore totals force this two-level description.

For the other heavy shore replace (i,j) by (i',j')=(b−j,a−i). If u=a j+i and v=b j'+i', then b u+v≡b+1 mod Q. Thus the A congruence u≡1−(a−1)k is carried exactly to the B congruence v≡1−(b−1)k. The binomial multiplicities agree, proving equality of the two heavy-shore counts, not just equality after summing levels. Each contributes separately because the heaviness location is determined by the multiplicity vector.

## Period, average, and an explicit fiber spread

When gcd(a−1,b−1)=1, the residue map k↦1−(a−1)k is invertible modulo Q, and Q is odd. The polynomial has a nonzero discrete Fourier component at every Q-th root of unity: neither 1+z nor 1+z^a vanishes at an odd-order root. Consequently the least eventual period of the count is exactly Q as well. Its mean over that period is 2^(a+b+1)/Q.

For a=16,b=15 one can replay the numerical bounds by accumulating binomial(a,i) binomial(b,j) in cell (a j+i) mod 239 for 0≤i≤16, 0≤j≤15. Then evaluate twice the cell weight at 1−15k mod 239. Among nonzero residues the minimum 64 occurs at 238 and the maximum 165,636,900 occurs at 8. The total over all 239 residues is 2^32. These are fiber counts for labeled multiplicity vectors, not the number of ordered probe transcripts.

This gives a closed form in the extremal two-star family, complementary to the [general bounded-width exact-cover counting algorithm](https://github.com/eliottcassidy2000/math/blob/a1504a3c85c129ad795776cf5870e3fd5aa8aafa/research/paired-two-edit-binary-demand-exact-cover-counting.md). It is not a new fixed Rule 30 read bank.
