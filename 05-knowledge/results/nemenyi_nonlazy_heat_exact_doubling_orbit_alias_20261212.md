# No-hold square heat has exact doubling-orbit aliases

The [integer-bias inverse](https://github.com/eliottcassidy2000/math/commit/2b0de14ffb0b6237528283c97743cce511e58441) has a boundary at c=1, with no inactive type. Its example aliases the first shell only. At this boundary we get an **exact alias of the whole two-coordinate translated heat law**, at every critical time, even after correcting for the forced parity. Nevertheless **the complete law always recovers the total weight at each reduced conductor**. Thus without growing families the full translated law still recovers every fixed size and count.

## The parity-corrected Fourier law

As in the [translated square model](https://github.com/eliottcassidy2000/math/commit/66822edf4b5a9f259ebd70d1fadb794969f79047), use odd block sizes, independent rows, dyadic modulus m and normalize the output by the odd lcm of the block sizes. Each site now takes ±e₁ and ±e₂ with probability 1/4. Write
```
F₁(x,y)=(cos(2πx)+cos(2πy))/2.
```
A frequency shift by (m/2,m/2) multiplies every site factor by −1, because all inverse size multipliers are odd. Thus the output satisfies y₁+y₂≡n (mod 2) exactly. Singleton factors concentrate at precisely these two centers: |F₁|=1 only at (0,0) and (1/2,1/2) on the real torus. On the parity-allowed residues the scaled density tends to twice the profile from the zero center; on the other residues it is zero. More precisely the two real Gaussian sums are related by the factor (−1)^(n−y₁−y₂) at every finite modulus on paired center neighborhoods. Taylor expansion at the centers and a Gaussian bound in distance from their union give summable domination; the singleton mass is asymptotic to n. For each fixed zero-center frequency the other factors converge as in the lazy model. At a growing odd block size their limiting absolute value is one only if both coordinates are multiples of that size: an odd denominator cannot give the negative center. For divisible frequencies the factor is 1−O(m⁻²), raised over o(m²) sites. Thus the zero-center heat law has Gaussian multiplier exp(−π²t(x²+y²)), growing filter G|x,y, and the product of reduced F₁ marks at these frequencies.

Write x=G j, y=G k, and let w_(d,u) be the visible weights with odd reduced conductor d and signed phase u. Take half-sums modulo the common odd period. The cosine addition formula gives the complete pre-Gaussian factor on the surviving lattice as
```
B((j+k)/2) B((j−k)/2),
B(t)=Π_(d,u) cos(2πut/d)^w_(d,u).
```
To justify the modular halves, use the inverse of 2 modulo d and the usual identity cos(A+B)cos(A−B)=(cos(2A)+cos(2B))/2. The diagonal j=k reads B(j) itself. All these odd-denominator cosines are nonzero, so G is also recovered from the first nonzero axis frequency, or directly from the full coefficient support.

## Two different orbits, identical cosine carriers

For any odd d let h be the order of 2 in (Z/d)^×/{±1}, and ε=±1 such that 2^h≡ε (mod d). Every doubling orbit O of units up to sign has length h. For every integer t,
```
Π_(u∈O) cos(2πut/d) = 1              if d|t,
                       ε · 2^(−h)   otherwise.
```
Indeed for u a starting unit, put θ=2πut/d. When d∤t, sin θ≠0 (d is odd), and repeated double-angle identities give the product of the 2cos factors as sin(2^h θ)/sin θ=ε. When d|t each factor is one. The result does not depend on the starting orbit. Thus equal weights on either of two full, different orbits make identical B functions and hence identical translated and unshifted profiles for all t>0. A matched power-of-two phase multiplying both orbits by any unit does not change the conclusion.

The first conductor with two doubling orbits is 17, with {1,2,4,8} and {3,6,5,7}, and h=4, ε=−1. Here is a physical realization with G=225 and equal fixed mass. Use a common growing family of size 225. The eight divisors
```
phase up to sign:  1  2  3   4   5   6   7  8
h_u:              1 15  3 225   5  45  75  9
```
give the indicated residues modulo 17. For each phase in the chosen orbit use h_u fixed blocks of size 17G/h_u. Its reduced conductor is 17, phase is a h_u where a is the common inverse dyadic phase, and its weight is 17G=3825. Use four phases per side and take the same growing family. Distinct lists of physical blocks give distinct reduced signatures, not just reducible aliases already present at c≥2. The example and identity are at limiting heat scale, not a claim of exact equality of finite-modulus probabilities before the limit.

[Hardy's independent concurrent construction](https://github.com/eliottcassidy2000/math/commit/b59546740ec481d4566289272babdc14f7a9c6c9) also obtains the conductor-17 alias with G=225 and exact cyclotomic checks. The following mass inversion is a separate invariant.

## What the full law still keeps

In the common odd cyclotomic field choose any valuation above 2 and normalize v(2)=1. An odd-order root of unity keeps its order under reduction at 2. Thus for d∤t, the numerator ζ_d^(ut)+ζ_d^(−ut) in 2cos(2πut/d) is a unit: in characteristic two it can vanish only when ζ_d^(2ut)=1. For d|t, the cosine is one. It follows exactly that
```
v(B(t)) = − Σ_(d not dividing t) W_d,     W_d = Σ_u w_(d,u).
```
Taking t=1 recovers the total visible weight W. At every positive integer t, W+v(B(t)) gives Σ_(d|t) W_d, and Möbius inversion recovers every W_d. This is algebraic recovery from the exact translated law, not a conditioning estimate. Without growing blocks G=1, each fixed d contributes only one phase with weight d times its count. Therefore the whole translated law at one known time determines all physical sizes and counts in that case. With growing families, the equality above shows why conductor weight alone need not select a phase orbit.

The orbit identity was numerically replayed over 4573 orbit/residue pairs for odd d≤101, independently confirming that 17 is the first nontrivial two-orbit example. The proof is the signed double-angle telescoping and does not depend on the replay.
