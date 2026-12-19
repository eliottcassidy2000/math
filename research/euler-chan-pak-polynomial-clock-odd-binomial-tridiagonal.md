# An exact tridiagonal odd-binomial model for the Chan–Pak clock

The [68-bit transient replay](https://github.com/eliottcassidy2000/math/blob/89d5cde9b9257334400149c5a62adc1920b87b8a/research/chan-pak-dyadic-polynomial-state-transient-through-68.md) can be expressed without argument coordinates. Set
```
p_m(x)=x ∏_(1≤i≤m)(x²−i²),   q_m(x)=p_m(x)/(2m+1)! = binom(x+m,2m+1).
```
For the wrapper operator Bf(x)=x²f(x)+x(f(x+1)−f(x−1)), the exact action is
```
B p_m = p_(m+1) + (m²+6m+3)p_m + m(2m)(2m+1)p_(m−1),
B q_m = (2m+3)(2m+2) q_(m+1) + (m²+6m+3)q_m + m q_(m−1).
```
Omit the last term at m=0. Thus the transient question for integral odd polynomials is a tridiagonal matrix on a factorial-weighted coefficient lattice, rather than an argument ring of size 2^s.

**Proof.** Use x²p_m=p_(m+1)+(m+1)²p_m. For the difference term use the two exact product identities
```
p_m(x+1) = (x+m)(x+m+1) p_(m−1)(x),
p_m(x−1) = (x−m)(x−m−1) p_(m−1)(x)
```
for m≥1, by comparing the factors in the consecutive products. Their difference after multiplication by x is (4m+2)x² p_(m−1)=(4m+2)(p_m+m²p_(m−1)). Adding gives the first recurrence, and factorial division gives the second; m=0 is direct.

**Exact norm.** For any finite combination f=Σ a_m q_m, its minimum 2-adic value over the integers is exactly min_m ν₂(a_m). Indeed all q_m are integer-valued (also at negative integers). At x=j+1 the evaluations vanish for m>j and give q_j(j+1)=1. Thus evaluation at the positive integers is unit triangular, and one successively recovers each coefficient without division modulo 2^s. The integral odd-polynomial lattice is precisely a_m∈(2m+1)! Z in these coordinates, since the p_m are a monic integral triangular basis. For fixed precision, delete all coordinates with (2m+1)! divisible by 2^s. The truncated recurrence is exact on that lattice: the incoming coefficient at m from m+1 is the integer m+1, so the eliminated classes cannot feed nonzero values back below the cutoff.

This gives a sparse exact model and valuation test. It does not prove the observed all-precision contraction or change the known starting-clock bound.
