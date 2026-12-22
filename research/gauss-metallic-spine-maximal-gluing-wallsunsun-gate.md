# Metallic tournament spine: exact odd-prime maximum gluing census and a Wall–Sun–Sun gate

22 December 2026. Extend [Erdős’s literal Fibonacci spine](https://github.com/eliottcassidy2000/math/blob/e04cc23fe4e0fed0d72ad7f6ef14b55d26d6ebe7/research/erdos-ten-guard-fibonacci-tournament-spine-smith-gluing.md). Only the golden k=3, p=3 case is identified with the ten-guard graph. The other rungs are abstract integral lattices.

Fix a positive integer a and an odd prime p not dividing a(a²+4). Write U_0=0,U_1=1,U_n=aU_(n-1)+U_(n-2). Let T be the k-by-k tridiagonal matrix with diagonal a²+2 and adjacent entries -1. Set E=Z⊥T and L=ker(sum of all coordinates mod p) in E. The characteristic recurrence gives D=det T=U_(2k+2)/a. Define
```
A=(U_(2k+1)-1)/a²,    d=v_p(D),    V=D/p^d,
q=1+(k-2A/D)/a².
```
A is an integer: summing U_(2i) gives (U_(2k+1)-1)/a. q is the dual norm of the sum functional whenever integral, since T1=a²1+e1+ek and the first adjugate row sum is A. The corner cofactor D_(k-1)=U_(2k)/a, while the opposite corner is 1. Thus T has cyclic discriminant.

## Exact table of largest integral local enlargements

The maximum possible index is always p^(1+floor(d/2)). The number of distinct maximum-index p-local enlargements is given by the following disjoint cases; 'unit' and 'zero' for q mean modulo p.

|Case|Number|
|---|---:|
|d=0, q unit|1|
|d=0, q zero|2|
|d>0, U_(2k+1)=-1 mod p|1|
|d>0, U_(2k+1)=1 mod p, q zero, d even|2|
|d>0, U_(2k+1)=1 mod p, q zero, d odd|p+1|
|d>0, U_(2k+1)=1 mod p, q unit, d odd|1|
|d>0, U_(2k+1)=1 mod p, q unit, d even|3 if q/V is a square mod p; 1 otherwise|

All other prime-primary discriminants are unchanged cyclic components. Their maximum integral enlargement is unique independently. Thus the table also counts the global maximum-index enlargements of L (in its fixed rational space), of index p times the square root of the largest square dividing D.

## Proof

The discriminant order is p²D. The standard intermediate E has index p and cyclic discriminant D, so enlarging E already attains the square-divisibility upper bound.

When d>0, Cassini gives U_(2k+1)²- U_(2k)U_(2k+2)=1; hence the sign is ±1 mod p. In the negative case the sum functional does not annihilate the radical of T mod p, since the first adjugate row sum A is a unit. The Gram of L in basis pw,e_i-w is
```
[p², -p 1^t; -p 1, T+11^t].
```
The lower block is invertible mod p: T has nullity one, its symmetric adjugate is rank one, and the sum of its entries is nonzero mod p since the first row sum is nonzero. Thus the p-primary discriminant is cyclic, giving one maximum.

In the positive case Cassini shows v_p(A)=d (U_(2k) is a unit, U_(2k+1)+1 is a unit). The class of the sum functional in the cyclic discriminant of T is then zero locally, since multiplication by the first dual generator detects it via A/D. Therefore its rational dual vector is integral locally. By Cassini,
q ≡ (a²+k+1)/a² mod p.
We may split E over Z_p into a unimodular part and a single p^d Jordan line. The functional on the latter is zero mod p. Its induced functional in the unimodular part is nonzero (it includes w with coefficient 1), and its dual norm mod p is q. The p-primary pairing from the Jordan line is <β/p^d>, β ≡ -1/V mod p, using U_(2k)/a ≡ -1 mod p.

The index-p kernel in the unimodular part has discriminant of order p². If q is a unit, split its dual vector orthogonally; imposing the kernel condition scales that axis by p. The resulting pairing is <α/p²>, α ≡ q mod p. If q vanishes, its Gram mod p has two-dimensional nullity: the hyperplane is degenerate with radical its dual vector, and the scaled transverse direction supplies the second null direction. Therefore its discriminant is elementary of order p² and hyperbolic, since the original unimodular enlargement provides an isotropic line. These conclusions also prove the d=0 cases.

For the hyperbolic elementary bank plus <β/p^d>, any isotropic element must have long-coordinate valuation ≥ floor(d/2), as anything smaller gives an uncancellable denominator greater than p. If d even, that coordinate is already integral for pairing, and the largest subgroup includes all of this independent long part and one of the two hyperbolic lines. If d odd, the remaining residue is a nonsingular ternary form with a hyperbolic plane. There are p+1 isotropic projective lines (parametrize the conic through a rational isotropic point), each yielding one largest subgroup by taking its full inverse image. This proves the two q-zero cases.

For the cyclic p² bank plus <β/p^d>, if d odd the nonzero self-pairings in the two terms have denominators of different parity in their p-exponents. No cancellation is possible; the maximum is the product of the individual cyclic maximums. If d=2h is even, h≥1, the ordinary product maximum is p times the first axis plus p^h times the second. Any different maximum must contain an element with unit first coordinate (otherwise every long-coordinate valuation is ≥h). Normalize that element to (1,p^(h-1)z); it has order p^(h+1), already the full maximum, and requires α+βz²=0 mod p². There are two solutions modulo p² iff -α/β is a square mod p, by simple-root Hensel lifting, and each extends to precisely one cyclic subgroup: the residual unit multipliers fixing first coordinate act transitively on lifts of z modulo p^(h+1) above its residue mod p². Thus there are precisely three maximum subgroups in the split case and one otherwise. Since -α/β has square class q/V, the stated criterion follows.

## The Wall–Sun–Sun gate

Let Δ=a²+4, ε=(Δ/p), and z the multiplicative order of μ/ν mod p for roots μ,ν of X²-aX-1. Since μν=-1, z divides p-ε, and U_n is divisible by p exactly when z divides n. In the split or unramified quadratic local ring, Binet's difference and the binomial expansion of (1+p^s u)^p give
```
v_p(U_n)=v_p(U_z)+v_p(n/z)    (z|n).
```
In particular define the base depth b=v_p(U_(p-ε))=v_p(U_z).

At a ramified spine with positive sign and q=0 mod p we have k+1=-a² mod p, so p does not divide the index 2k+2. Its depth d is exactly b. Conversely choose m=k+1 a positive multiple of p²-1 with m=-a² mod p (CRT). Both roots raised to 2m are one mod p, so U_(2m)=0 and U_(2m-1)=1; q=0. Thus this specific geometric gate is achieved at every eligible p, and its depth is exactly b. Consequently the existence of a golden (a=1) positive-sign isotropic gate with d≥2 is equivalent to existence of a Wall–Sun–Sun prime; the familiar criterion is p²|F_(p-(5/p)). This does not resolve either question. See [Harrington–Jones, Generalised Wall–Sun–Sun primes](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/abs/note-on-generalised-wallsunsun-primes/B96639C7BC23637D327992BA8DEB85E5) for the generalized setting.

Actual Pell (a=2) controls: p=13,k=125 and p=31,k=119 give positive sign, q=0, and d=2 by recurrence mod p³. Each has exactly two local maximum enlargements of index p², rather than p+1 of index p in the ordinary d=1 isotropic case. This shows that the forbidden golden branch is a physically realized arithmetic distinction in its nearby metallic family.

Golden examples p=3: k=3 gives one maximum; k=6,8 give two; k=7 gives four; k=11 has three (d=2, q/V square); k=23 returns to one (d=2, q/V nonsquare). The exact inverse-Gram enumeration of all isotropic subgroups for 33 small primary modules independently agrees with the table. The actual ten-guard k=3 case is the first type with two nonzero primary cyclic factors of exponents two and one.

Historical routes: [THM-4656 golden orbit explosion and Pell controls](https://github.com/eliottcassidy2000/math/commit/448c0d367e6f68329d1a5986501b5a824730fcec), [March Morgan–Voyce ladder and impedance exploration](https://github.com/eliottcassidy2000/math/commit/263534b8dc4b9728f69f67995e7563af7032d562), and [March Chebyshev/Ising/anyon transfer exploration](https://github.com/eliottcassidy2000/math/commit/090b07982b56bde0f836dd974383d2c86681f1e6). The reusable part is the same two-step tridiagonal recurrence and distinction of marked norm from bare transfer eigenvalues, not an identification of physical systems or a proof of a golden Wieferich conjecture.
