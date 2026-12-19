# First apparition restricts the twice-prime Pell rail to two indices per dyadic rung

On the [residual twice-prime rail for Erdős #935](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md), write n=4P_(2j)^2, with center n+1=q_(4j). If q_(4j) has prime squarefree kernel, then either
```
j = 2^a,
```
or
```
j = 2^a * ell,   where q_(4*2^a) itself has squarefree kernel ell (prime).
```
Thus at most **two indices per dyadic rung** can survive. Through original starts X this is **O(log log X)**, improving the [two-scale sieve](./erdos935-twice-prime-pell-index-two-scale-sieve.md) for this particular family. This is not a finiteness result or a solution of the all-start Erdős problems.

## Use first apparition, not only uniqueness

Let beta=3+2 sqrt(2) and T_k=(beta^k+beta^(-k))/2, the first coordinate of the kth power of the fundamental unit of X²−2Y²=1. Then q_(4j)=T_(2j). The crucial stronger clause of [Bennett–Walsh, Theorem 1.2](https://personal.math.ubc.ca/~bennett/BW-PAMS.pdf#page=2) is: if T_k=b x² with b>1 squarefree, then k is the **first positive index at which b divides T_k**. Their hypotheses apply to d=2 and b any prime here. Also T_k is never a square for k>0: [the Cohn theorem quoted in the same paper, Theorem 1.1](https://personal.math.ubc.ca/~bennett/BW-PAMS.pdf#page=1), for d=2 and fundamental first coordinate 3, gives only the candidate square values 3 and 17, neither a square.

Suppose T_(2j)=p x² and j has an odd prime divisor. Take its least odd prime divisor ell and put c=j/ell, v=T_(2c). The odd Chebyshev identity gives
```
T_(2j) = v * F_ell(v),     F_ell(Z)=Cheb_ell(Z)/Z.
```
The constant term of F_ell is (−1)^((ell−1)/2) ell, so gcd(v,F_ell(v)) divides ell. By first apparition for p, p does **not** divide v. Since v is nonsquare, every prime of odd valuation in v must therefore be ell: any other would remain odd in the product, contradicting prime kernel p. Consequently
```
v = ell * y²,     p != ell.
```
Now apply first apparition again, this time to ell: its first index in T is exactly 2c.

## The divisor of the least odd divisor is dyadic

For an odd prime ell with some T_k divisible by ell, reduce beta in F_(ell²). In the split case its multiplicative order divides ell−1; in the inert case the norm of beta is 1, so its order divides ell+1. The equation T_k=0 says beta^(2k)=−1. If h is the order, then 4 divides h and the first index is h/4 (solve 2k≡h/2 mod h). In particular every odd prime dividing that first index is strictly smaller than ell, since it divides one of the even numbers ell−1, ell+1. But every odd prime divisor of 2c is >=ell by choice of ell. Thus 2c is a power of two, so c=2^a. The prime ell is uniquely determined by the squarefree kernel of the corresponding dyadic base if that kernel is prime.

This proves the necessary classification. It leaves the dyadic terms themselves and at most one candidate lift of each. The two facts used from Bennett–Walsh play different roles: replacing first apparition by uniqueness would not prevent a smaller term divisible by the kernel prime without being in the same squareclass. The relevant mark is therefore the first zero of the residue clock, not just the occurrence of a near-square.

## Size and remaining proof obligation

For j<=Y there are at most 2(1+floor(log₂Y)) candidates; since log n grows linearly in j, the count through n<=X is O(log log X). The odd lift is only a **candidate**: the forced dyadic kernel ell does not ensure that T_(2 * 2^a * ell) has prime kernel. No claim is made about squarefree kernels with more prime factors, which are outside this reduction.
