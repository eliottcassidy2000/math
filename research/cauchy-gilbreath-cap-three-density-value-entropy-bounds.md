# Entropy bounds for the singular cap-three density values

The [singular value law](https://github.com/eliottcassidy2000/math/blob/ba374de8177172225e26d4146705536c531c1389/research/cauchy-gilbreath-cap-three-density-values-singular-tail.md) gives an ergodic doubling-invariant probability on the fractional part of the [cap-three density](https://github.com/eliottcassidy2000/math/blob/c35cb578cd62b9ea63f2eefee9172098b2fca7bb/research/gilbreath-cap-three-density-relative-to-biased-bits.md). Its almost-sure dyadic dimension is the binary entropy rate h, and
     
    H₂(1/4) ≤ h < H₂(3/8),
     
numerically about 0.8113 to 0.9544. This is dimension in density-value space, not the dimension of the address measure.

Let R_i=Σ_(j≥0)2^(−j) Z_(i+j) for geometric Z with P(Z=z)=(2/3)3^(−z), and C_i=floor(R_i). Then C_i=Z_i+floor(C_(i+1)/2). The consecutive binary digits of the fractional part of R_0 are C_i mod 2 for i≥1. These digits form an ergodic stationary process; its entropy equals the limit of H(D_1 | D_2,…,D_h), by the chain rule and stationarity. Binary Shannon–McMillan–Breiman identifies it with the almost-sure dyadic dimension.

For the lower bound, condition on the entire future Z sequence. The parity of Z_i is odd with probability 1/4, independently of the future. The carry from floor(C_(i+1)/2) merely chooses whether to complement that Bernoulli bit. Thus the conditional entropy is H₂(1/4); conditioning only on future binary digits can only increase it.

For the upper bound, write F(u)=P(R_0<u). The known E R_0²=2 gives F(4)>7/8 (the second-moment bound is strict because R has full support). Conditioning on Z_0 gives F(2)=(2/3)F(4)+(2/9)F(2), so F(2)>3/4. The carry floor(C_(i+1)/2) is even when R_(i+1)<2; when it is odd it complements the input parity. Thus P(D_i=1) ≤ 1/4+(1/2)P(R_(i+1)≥2)<3/8. Also P(D_i=1)≥1/4. The unconditional single-digit entropy is strictly below H₂(3/8), so the entropy rate is too.

These bounds use exact geometric inputs rather than assuming binary digits are independent after carries. They do not bound a prime-gap statistic.
