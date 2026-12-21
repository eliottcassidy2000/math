# The sharp high-mass gap factors through one exact quotient

The [high-mass gap exponent](gauss-arithmetic-tensor-mass-noisy-cyclotomic-gap-order.md) is N/s on an odd clock N, where s is its least divisor ≥5. With N>s, **every** difference of binary masks attaining that exponent is a periodic lift of an equal-cardinality mask difference from C_s. This also identifies the sharp leading constant without enumerating 2^((N−1)/2) masks.

Use the integer tape B from the preceding note: B_0 is twice the mask-count difference, B_±j lie in {−1,0,1}, and its Fourier coefficient at r is twice the Taylor bracket. Equality in the exponent forces all its nonzero frequency orders to lie in {3,s}. Here s is either a prime ≥5 or 9. If s=9, or if 3 does not divide N, periodicity modulo s follows immediately.

Otherwise s is a prime and the tape is periodic modulo 3s, of the form U(k mod 3)+V(k mod s). Reflection symmetry makes the rows for residues 1 and 2 mod 3 equal. Write their entries as b_0,…,b_(s−1), and the row for residue zero as b+alpha. The row difference alpha is an integer, and |alpha|≤2 by looking at any nonzero column (both addresses there are outside the exceptional origin). The zero-sum rule gives

    3 sum_j b_j + s alpha = 0.

Since s is coprime to 3, alpha is divisible by 3, hence zero. The apparent order-three component disappears even when it could have coexisted with order s by Fourier order alone. Thus B is periodic modulo s in every case. Since N>s, its value at zero also occurs at the nonzero address s, so the even B_0 must be zero. The two small masks therefore have equal cardinality. Conversely any nonzero such period-s mask difference has no eligible shorter mode and attains exponent N/s by the preceding theorem.

The repetition factor N/s in the first Fourier coefficient cancels the Taylor denominator r=N/s. The exact leading constant for the minimum gap is therefore

    min |sum_(j=1)^((s−1)/2) c_j cos(2πj/s)|,
    over nonzero c_j in {−1,0,1} with sum c_j=0.

In particular, for every composite N divisible by 5 (so s=5), the minimum gap is asymptotic to **(sqrt(5)/2) t^(−N/5)**, and the maximizing cancellations have just one possible difference pattern up to exchanging the masks: give the two signed residue pairs mod 5 opposite signs, and give multiples of 5 zero. Common selected characters may be added without affecting the gap. At N=45 this explains both the ninth power and its constant; at N=25 it explains the fifth power with the very same constant.

This is an exact quotient for a high-mass formal comparison record. It is not the cyclotomic cost-equality quotient at mass two and it does not relate these records to actual prime gaps.
