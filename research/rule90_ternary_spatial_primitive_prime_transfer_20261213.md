# Rule 90 forces a new time prime at every ternary scale

Extend the [15/27/36 clock comparison](https://github.com/eliottcassidy2000/math/commit/379481238f6570bcc3e13961725a77e6cf0f42d4). For j≥2, at a primitive spatial 3^j-th root z, Rule 90's multiplier λ=z+z^−1 has a prime divisor p of its multiplicative order with ord_p(2)=3^(j−1). For j=2,3 the primes are 7,73, both in the 78,557 cover on exponent guards of periods 3 and 9.

Proof. The order of 2 modulo 3^j is 2·3^(j−1), from v_3(2^(3^r)+1)=r+1 by lifting the exponent, and its half-power is −1. Frobenius fixes λ exactly when it sends z to z or z^−1, the two roots of X²+λX+1. Thus the least Frobenius exponent is m=3^(j−1). In particular λ lies in F_(2^m) but not in its maximal proper subfield F_(2^(m/3)). Put B=2^(m/3). The order of λ divides (B−1)(B²+B+1) but not B−1. The two factors are coprime: their gcd divides 3, while B≡2 mod 3. Hence a prime p dividing the order divides B²+B+1 and not B−1. The order of 2 at p divides m but not m/3, so it equals m. The Rule 90 impulse evaluates to the unit 1 at z, so its time period on the 3^j-site cycle is divisible by the order of λ. No full primitive-order hypothesis on λ is needed.

What transfers is a new prime suitable for a period-3^(j−1) arithmetic guard. The choice of phase on a given multiplier, the smallest CRT lift, and Fermat primality do not transfer.
