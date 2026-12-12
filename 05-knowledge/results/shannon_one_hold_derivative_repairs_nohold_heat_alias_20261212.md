# One hold derivative removes every exact no-hold heat alias

The [no-hold alias classification](https://github.com/eliottcassidy2000/math/commit/85062ebc581845a72a429ed65feac0c1db2ac945) loses signed doubling-orbit information at c=1. The [integer-bias inverse](https://github.com/eliottcassidy2000/math/commit/2b0de14ffb0b6237528283c97743cce511e58441) changes the bias to c≥2. Here the **first variation at c=1 itself**, in the translated one-coordinate axis observer, recovers all reduced weights at once, for arbitrary odd composite conductors as well as prime powers. The primitive Fourier blocks are uniformly invertible in Euclidean norm.

Write G for the surviving lattice period and s for the frequency index on its axis. Remove the known singleton Gaussian. The resulting axis factors for bias c are positive at c=1 for all surviving frequencies (the reduced conductors are odd). The right log derivative is
```
L(s) = sum_(k,u) w_(k,u) [1/(1+cos(2pi u s/k)) − 1/2].
```
Here u ranges over units modulo sign. A normalized translated axis law at one positive time determines the surviving lattice, and a first bias derivative of that law gives L after removing the Gaussian and dividing by the positive coefficient. This assertion concerns an exact derivative, not stability of measuring an arbitrarily small change at finite precision. It needs no two-dimensional local-limit claim at the parity boundary.

## Primitive block

For each odd k≥3 put g_k(s)=1/(1+cos(2pi s/k)) for s mod k and let K_k(a) be its normalized additive Fourier coefficient. The partial-fraction identity for csc squared gives
```
g_k(s) = (2k²/pi²) sum_(n≡2s+k mod 2k) 1/n²
K_k(a) = (2k/pi²) sum_(n odd, n≠0) e_k(−bar(2) a n)/n².
```
Bar(2) is the inverse of 2 modulo k. At primitive frequencies a/k, the local matrix taking weights to coefficients is B_(a,u)=K_k(a/u) for units modulo sign. It is diagonalized by the even multiplicative characters on U_k. Its eigenvalues are all nonzero and in fact have absolute value at least 1/2.

**Calculation including imprimitive characters.** Take even chi modulo k induced by primitive chi* of conductor f|k, and let b=−bar(2). In the sum for the chi-eigenvalue use the factor 1/2 for identifying signed units. Extend chi* to integer arguments by zero on nonunits. Inclusion–exclusion at the primes dividing k but not f gives
```
sum_(x in U_k) conj(chi(x)) e_k(b n x)
 = sum_(r|k, (r,f)=1) mu(r) conj(chi*(r))
       · sum_(y mod k/r) conj(chi*(y)) e_(k/r)(b n y).
```
Write m=k/(rf). In the inner sum the lifts from modulus f cancel unless m divides n. When it does, the inner value is m tau(conj(chi*)) chi*(b n/m). This is the usual primitive finite Gauss sum identity, including f=1 with tau=1. Because m is odd, the n-sum splits into positive odd terms and their identical negatives; its factor two cancels the signed-unit factor 1/2. Summing n/m yields (1−chi*(2)/4)L(2,chi*). Summing r yields the product over prime q|k with q not dividing f of (1−q conj(chi*(q))). Thus the absolute eigenvalue is
```
(2 f^(3/2)/pi²) |1−chi*(2)/4| |L(2,chi*)|
 · product_(q|k, q∤f) |1−q conj(chi*(q))|.
```
For the trivial character f=1 this equals one quarter times the product of q−1 over primes dividing k, at least 1/2. Otherwise f≥5 (there is no nontrivial even primitive character of conductor 3), |1−chi*(2)/4|≥3/4, and |L(2,chi*)|≥2−zeta(2)>1/3 by absolute convergence. The product factors are at least q−1≥2, so even ignoring them the value is > f^(3/2)/(2pi²)>1/2. Since the finite Fourier diagonalization is unitary, each block inverse has Euclidean norm at most 2.

## Global uniqueness

If two finite reduced signatures have identical derivatives, let D be a common period and choose a largest differing k under divisibility. An additive Fourier frequency a/k with gcd(a,k)=1 receives contributions only from conductors divisible by k. The constant term −1/2 makes no contribution there, and no other differing conductor is divisible by this maximal k. All those primitive coefficients therefore give B applied to the weight difference at k. Invertibility forces that difference to vanish, a contradiction. With a candidate conductor list one can implement the same descending solve. The bound 2 is a local block bound after larger conductors have been subtracted, not a uniform stability estimate for a noisy series.

Thus an infinitesimal hold measurement repairs even composite aliases that evade all no-hold heat times, all translated offsets, and any prescribed finite initial list of ordinary moments. It does not erase the actual reduced-size alias already created by the common growing filter.
