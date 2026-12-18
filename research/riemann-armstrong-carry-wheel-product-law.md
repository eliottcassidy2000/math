# Two-digit Armstrong carries: exact wheel factors and a product limit

This complements the [actual-prime sparsity](https://github.com/eliottcassidy2000/math/blob/cd2188ae38cea3efa5cc1a6b8c5712b9290b1d4f/research/littlewood-armstrong-two-digit-twin-erasure-log-saving.md) and the [localized actual-prime upper bound](https://github.com/eliottcassidy2000/abstract-structures/blob/6bdda15fb50876dc75ea5bf0145013b5066e9a87/abstract-concepts/armstrong-primes-radial-log-all-radix-regularity.md). It gives an exact distribution for the fixed-wheel **candidate** model, not an asymptotic for primes.

Use the [prime-oriented carry chart](https://github.com/eliottcassidy2000/math/blob/d2326984fdc560650108b8493db43d8254f682a2/research/narcissistic-value-ordered-two-digit-sieve.md)
```
n = a²+(at+1)²,       b = a(1+t²)+t,      a,t≥1.
```
Count parameter pairs, not distinct composite values. Put R=sqrt(X), radial coordinate x=sqrt(n)/R, and radix exponent y=log(b)/log(X). Fix a squarefree wheel Q and shifts H, with 0 in H, and keep only pairs with gcd(product_(h in H)(n+h),Q)=1. Normalize the count by R log R. Then the candidate measures converge to constant density **2 D_Q** on [0,1]×[1/2,1], where D_Q is the product of the exact local surviving fractions below. In particular, any fixed admissible wheel leaves the radius and the radix exponent asymptotically independent. A leading-order geometric bias in their joint law cannot come from a fixed wheel alone.

## Proof of the two-coordinate limit

First use x'=at/R and s=log a/log R. For 0<=u<v<=1 and 0<=r<w<=1, count rR<at<=wR and R^u<=a<R^v in one specified (a,t) residue pair modulo Q. For each a of the given residue, the count of t is (w-r)R/(Qa)+O(1). The total floor error is O(R), and the harmonic sum over a is (v-u)log R/Q+O_Q(1) by summation on an arithmetic progression. Thus the limit for each residue pair is uniform in (x',s) with density 1/Q²; interval boundaries have zero mass.

Replacing x' by x and restricting to n<=X changes none of this. On s<=1-epsilon, a/R tends uniformly to zero, and the difference between sqrt(n)/R and at/R is at most (a+1)/R. The exceptional top strip has limiting mass at most epsilon before residue filtering. Likewise, on x'>=epsilon and s<=1-epsilon, log(at)=log R+O_epsilon(1), and
```
b = at² [1+1/t²+1/(at)],    log(b)/(2 log R) = 1-s/2+o(1).
```
The discarded radial strip also has limiting mass at most epsilon. Taking epsilon to zero gives the product law and the factor two from the change of exponent. Summing residues then factors by CRT. Equivalently, an admissible finite wheel costs a scalar density, not a preferred radial strip or a preferred range of radices.

## Exact local factors, even at small odd primes

At odd p, set chi to be the quadratic character, including chi(0)=0. For a target n=z modulo p, on a≠0 the change c=at+1 is invertible. On a=0 all p choices give n=1. Consequently the exact number N_p(z) of parameter pairs over z is
```
z=0:   N_p(0) = (1+chi(-1))(p-1),
z≠0:   N_p(z) = p-chi(-1)-1-chi(z) + p [z=1].
```
For nonzero z, the conic a²+c²=z has p-chi(-1) points: at split primes factor (a+ic)(a-ic), and at inert primes count a nonzero quadratic-field norm fiber. Removing a=0 eliminates 1+chi(z) points and the true a=0 carry row adds p at z=1. The zero level is two lines at a split prime and just the origin at an inert prime; removing a=0 proves its formula. At p=2 the two fibers have N_2(0)=1 and N_2(1)=3.

Use the **distinct** forbidden residues z=-h mod p, including at bad primes where shifts collide. The factor is `1 - sum_z N_p(z)/p²`. At every odd prime, every nonzero z has a nonempty fiber; zero is missing exactly at inert primes, but zero is already forbidden by 0 in H. Hence the factor vanishes exactly at the ordinary prime-tuple inadmissibility primes. For example the symmetric triple {-2,0,2} is killed at p=3; twins are allowed. Their raw densities can differ by orientation at a particular prime because z=1 has the extra carry row. This is a precise local asymmetry, not the signed Hardy–Littlewood cancellation.

## The twin orientation bias survives every larger wheel

Write D_+ and D_- for the wheel fractions for H={0,+2} and H={0,-2}. Including 3 starts their ratio at 4/5. The prime 2 and every split prime have equal contributions to the ratio. For inert p>=7 the ratio contribution is
```
[p²-p-chi_p(2)] / [p²-p+chi_p(2)].
```
The ratio factors for p congruent to 7 mod 8 are below one, and those for p congruent to 3 mod 8 (now p>=11) are above one. Every log factor has magnitude at most 2/(p²-p-1) by log(1+x)<=x, so the ratio has an absolutely convergent, positive limit over all primes. The increasing factors alone have log sum at most
```
sum_(odd j>=11) 2/[j(j-2)] = 1/9
```
by telescoping and p²-p-1>=p(p-2). Thus for **every** wheel including 3,
```
D_+/D_- <= (4/5) exp(1/9) < 0.895.
```
So later primes cannot reverse the first unequal local factor even if we pick the wheel adversarially. This is a ratio of product-model densities, with the value ceiling first taken to infinity for each fixed wheel; it is not a statement about the ratio of actual twin counts.
