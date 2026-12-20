# Exact collision dimension of the four-label deficit

The [Shannon dimension bracket](https://github.com/eliottcassidy2000/math/blob/55b718ad88701d3970696ee4ee8a8e52756c5b81/research/erdos-omission-four-label-entropy-rate-bracket.md) is about typical information. A different exponent, the order-two Rényi (collision) dimension of the fractional dyadic law, has an exact algebraic answer:
```
D_2 = log_2(64/R) = 0.7537563362...,
R = largest positive root of
R^5−80R^4+2000R^3−15744R²+20480R−196608=0.
```
This is neither the typical dimension (~0.9053) nor the endpoint exponent. It measures the probability that two independent draws land in the same named dyadic cell.

Use [the six-state carry matrices](https://github.com/eliottcassidy2000/math/blob/3940cbcd6e90b31c8f4b84aa1caeb7b468cfef19/research/erdos-omission-four-label-binary-carry-gluing.md) M_0,M_1 in their integer scaling. Put v=(1,1,4,4,1,1), w=(3,1,2,2,1,3), and T=M_0⊗M_0+M_1⊗M_1. For the stationary output law, the sum of squared word masses at length h is
```
(v⊗v) T^h (w⊗w) / (576·64^h).
```
Let a_h be the integer numerator. Its generating function has denominator 1−80z+2000z²−15744z³+20480z⁴−196608z⁵ and numerator 576−27648z+332800z²−745472z³+1179648z⁴−6291456z⁵. A finite exact certificate is to start r_0=v⊗v, form r_j=r_0T^j through j=6, and check
```
(r_6−80r_5+2000r_4−15744r_3+20480r_2−196608r_1) T^j (w⊗w)=0,  0≤j<36.
```
Cayley–Hamilton propagates the identities for every j. The first six a_h are 576, 18432, 655360, 23887872, 879886336, 32662618112. The numerator and denominator are coprime (Euclidean algorithm mod 101 suffices). The quintic shifted by 37 has constant −275307 and all higher coefficients positive, so its unique root above 37 lies below 38. The positive-weight generating function has a singularity on its positive radius of convergence by Pringsheim's theorem; hence this root determines that radius. Equivalently the accessible nonnegative tensor matrix has this Perron growth rate.

The same exponent holds for the actual start S_0=1 and with the integer part retained. From the initial raw state 1, the stationary raw mixture is reached as a positive submixture of the output tails after two steps, since the second-step raw state distribution is positive on all three states. The output tail depends only on that state and its future. Thus the sum of squares of tail-word masses is bounded above and below by constant multiples of the stationary sum. Adding the first two reported bits and/or the integer part splits each tail cylinder into at most eight parts, changing its sum of squares by at most an additional constant factor. Finally the relevant stationary word weights have positive endpoint vectors, so their sum is comparable to a matrix norm of T^h and has an actual h-th-root limit. This is a result for the reference deficit law only.
