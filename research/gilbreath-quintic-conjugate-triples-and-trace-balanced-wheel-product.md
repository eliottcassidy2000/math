# Conjugate triples give the opposite quintic trace and a sharp balanced product

2026-12-14. The [quintic wheel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/6dc54eac522759339dfb2f64531c35c281c324e3/abstract-concepts/gilbreath-quintic-elliptic-trace.md) reads the trace a_p of the Bring elliptic quotient, and the [sharp-to-Abel factorization](https://github.com/eliottcassidy2000/abstract-structures/commit/1f43a2968b87ac5afa57608d594bcd14bbd1f176) retains the unresolved central factor for the original wheel. There is a different, *marked* wheel product for which the central elliptic factor cancels exactly: pair ordinary triples with a twisted triple read using one rational root and one conjugate pair.

Let F(x)=x⁴(x+1), p>5, and let r(t), c₂(t) be the number of distinct rational roots and irreducible quadratic factors of F(x)−t. Set
```
T_+ = Σ_t r(t)(r(t)−1)(r(t)−2),
T_- = Σ_t 2r(t)c₂(t).
```
These include the ramified finite fibers, always counting distinct roots. Write I_d=[p≡1 mod d], J=[p≡−1 mod 5], and let K be the rational root count of z³−3z²+8z−16. Then
```
T_+ = p−2 − a_p −12I_4−12I_5−3K,
T_- = p−4 + a_p +4I_4−4J−K,
T_+−3T_- = −2p+10−24I_4−12I_5+12J−4a_p.
```
In particular the contrast removes the branch cubic entirely. One can compute it by factorization over F_p: the quadratic pair need never be explicitly written in an extension field. It is not a count of the wheel over F_(p²), and not a count modulo the ring p². For p=7, T_+=0 and T_-=4, recovering a_7=2.

## Opposite trace, including the three branch corrections

The ordinary marked triple cover is the projective elliptic cubic with reciprocal coordinates [a:b:c] in the [atlas proof](https://github.com/eliottcassidy2000/abstract-structures/blob/6dc54eac522759339dfb2f64531c35c281c324e3/abstract-concepts/gilbreath-quintic-elliptic-trace.md); see also [Braden–Disney-Hogg, §4.5](https://link.springer.com/article/10.1007/s40879-023-00706-0) for the Bring quotient. Swapping a and b changes v=a−b to −v while preserving u=a+b and z=2u+c. In the elliptic model this is exactly (X,Y)↦(X,−Y), with the point at infinity fixed. Composing arithmetic Frobenius with that swap gives the local quadratic twist, with p+1+a_p rational points. Away from ramification, its fixed objects are exactly a conjugate pair in the first two ordered slots and a rational root in the third, counted by 2r c₂.

At a branch, use the atlas orbit averaging, with the extra coordinate swap. If a permutation of the five source labels has r fixed labels and c₂ two-cycles, the number of ordered triples fixed after swapping the first two slots is 2r c₂. Average this over the inertia coset, as follows.

* **Infinity:** the affine permutations of five labels x↦px+i have the needed fixed label and two-cycles only for p=−1 mod 5. The average is 4J.
* **Zero:** there is a fixed simple label plus affine permutations x↦px+i on four clustered labels. For p=1 mod 4, the shift by two contributes 4, and the other three shifts contribute zero. For p=−1 mod 4, the two types of reflection contribute 6 and 4 each, twice apiece. The average is 5−4I_4. No actual quadratic pair is present in the zero fiber.
* **Nonzero critical:** if K is 0,1,3 respectively, the average over the optional swap of the double-root cluster is 0,5,3. In the actual fiber the marked count is 0,4,0. Thus the net correction is K.

Subtracting the net corrections from p+1+a_p gives T_-. For T_+, the ordinary orbit count gives the corrections 12I_5, 3+12I_4, and 3K; the last one is the atlas's compact-cover count minus the actual distinct-triple count. This gives both formulas and hence the branch-free contrast. Direct fiber arrays over F_(p²), tested against the elliptic trace over F_p, agree for all 93 primes from 7 through 503.

## An unconditional prime-cutoff product for the balanced marks

After the bounded branch corrections, the two positive factors normalized by p+1 are 1−a_p/(p+1) and 1+a_p/(p+1). Let Q_p be their product. For the ordinary elliptic Frobenius eigenvalues α,β with αβ=p, direct multiplication gives
```
Q_p = 1−a_p²/(p+1)²
    = (1−1/p)(1−1/p²)^(-2) · L_p(Sym² E,2)^(-1).
```
The left side needs no choice of sign or local twist after the two marks have been paired. For the fixed conductor-50, non-CM curve, [Thorner's effective symmetric-power prime sum, Proposition 2.1 at m=2](https://arxiv.org/html/2002.10450), via partial summation, gives convergence of Σ_p(a_p²/p−1)/p. Thus the symmetric-square Euler product here converges to its boundary value (and the prime-power terms of its logarithm converge absolutely). Mertens' theorem now yields the exact limit
```
lim_(Y→∞) (log Y)∏_(5<p≤Y) Q_p
  = (15/4)e^(−γ) · ζ_>5(2)² / L_>5(Sym² E,2)  >0 .
```
Subscript >5 drops all factors at primes ≤5. The factor 15/4 removes those primes from Mertens' product. No elliptic central partial product appears in this marked, balanced statistic. This does **not** give the sharp limit for the original unmarked wheel; that is the distinct central-line problem in the cited factorization (compare [Conrad on partial Euler products](https://kconrad.math.uconn.edu/articles/eulerprod.pdf)). The local quadratic twist is chosen at each prime, not asserted to be one global quadratic twist.

## Archive draws

- [Third moment over Z/p²Z](https://github.com/eliottcassidy2000/math/blob/28a42ad0aa71beb68dfb0d27e7bfdc60d597bf66/research/gilbreath-quintic-p-square-third-collision-decodes-elliptic-trace.md): a separate trace decoder that requires no quadratic-pair mark. The present contrast removes K by combining two finite-field reads instead of centering a ring read.
- [The two marked Bring elliptic quotients](https://github.com/eliottcassidy2000/math/blob/de1f10a64d572e90d4a5aeb1a8435323f8b57449/research/fermat_quintic_pascal_wheel_two_elliptic_quotients_degree15_20261214.md): their isogeny preserves the trace. Changing Frobenius by a swap on a single marking instead negates that trace; it is not another isogeny of degree 15.
- [Triangular/Pythagorean polarization](https://github.com/eliottcassidy2000/math/blob/5c11248f3481e8c17027a2a070953d6df2c995b1/01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md) and [the tournament trace kernel](https://github.com/eliottcassidy2000/math/blob/4d7ba7da7a1a13c503d0807ecfa44b77b75a6646/research/tournament-trace-determinant-quotient-kernel.md): changing a retained sign can expose, rather than duplicate, a hidden invariant. Neither supplies a global shtuka or an identification of the wheel with a tournament.
