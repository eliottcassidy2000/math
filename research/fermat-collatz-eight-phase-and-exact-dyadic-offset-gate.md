# The mod-eight Fermat sieve and the exact dyadic offset gate

The older [Collatz multiplication-table dictionary](https://github.com/eliottcassidy2000/math/blob/b4de8536d7d671c847c591b6193149cbdbf74b7c/05-knowledge/results/chanpak_mod8_synthesis_span3_20261115/SYNTHESIS.md) and the [three-neighbor sieve](https://github.com/eliottcassidy2000/math/blob/4a6a568a88e9096e89532d47e261e3ae28360b22/research/fermat-orientation-three-neighbor-odd-prime-sieve.md) admit a common signed eight-phase read, plus a separate exact dyadic gate on the offset itself.

## The eight-phase read before collapsing multiplication-table signs

For odd a, the quadratic sum G(a)=sum_(x mod 8) exp(2πiax²/8) equals 4 exp(2πia/8): two squares land at 0, two at 4 and four at 1. For any odd prime p the signs of its real and imaginary parts, in order, are ((2/p),(-2/p)). Thus the h−1 sieve is exactly the real-positive gate and the h+1 sieve exactly the imaginary-positive gate. These gates can also be written as signs of the ×2 and ×(−2) multiplication tables modulo each odd prime power of odd exponent; at an even exponent the unmarked permutation sign is +1 even on a forbidden prime. Retaining the base-prime character repairs that exact information loss. Their product is (-1/p). For p≡3 mod4, the real-positive prime p≡7 mod8 preserves the Paley tournament under doubling; the imaginary-positive prime p≡3 mod8 preserves it under negative doubling instead. At p≡1 mod8 both gates open, while at p≡5 mod8 both close. This is one unit phase with two named projections, not two independent marks after multiplying primes together.

The Collatz normalization uses its own extra ternary read. In the two rails n=6m+ε with ε=±1, the conditions n≡ε mod8 and n≡ε mod3 are jointly n≡ε mod24, equivalently m≡0 mod4. In that diagonal rail notation m=(n−ε)/6 and (3n+ε)/4=9(m/2)+ε. Exact v₂(3n+ε)=2 follows on both diagonal rails. The off-diagonal rails are not obtained by silently dividing by 6; the signed affine slot must be retained. The Gaussian phase above has order eight under composition as a complex scalar. This is a concrete numerical phase counterpart of [real Clifford eight-periodicity](https://www.maths.ed.ac.uk/~v1ranick/papers/abs.pdf), but not an identification with the KO degree shift or a derivation of it.

## An exact dyadic gate of measure 7/24

For n≥2 put M=2^(2^(n−1)) and F=M²+1. Let u be the 2-adic square root of F with u≡1 mod4, which exists since F≡1 mod8; in fact u≡1 mod 2^(2v₂(M)−1), by (u−1)(u+1)=M². Normalize the actual Fermat offset by t=(M−h)/u. Then
```
2Mh−h²+1 = u²(1−t²).
```
The change of variable preserves Haar measure. The following is necessary and sufficient for the right side to be a square in Z₂:

- t even: exactly t≡0 mod4, contributing measure 1/4.
- t=±1 gives the two zero points, of measure zero.
- Otherwise t odd: choose ε=±1 with t≡ε mod4, and put t=ε+2^k v with v odd and k≥2. Then 1−t²=2^(k+1)[−v(ε+2^(k−1)v)]. Thus k must be odd, at least three, and the bracket must be 1 mod8. At k=3 this says v≡3ε mod8; for k≥5 it says v≡−ε mod8. There is exactly one named allowed class of v modulo 8 for each ε and k.

Summing the odd classes gives 2·sum_(k≥3 odd) 2^(−k−3)=1/24. Total measure is 7/24, independent of rung. The finite seed gates here can be written directly on h by translating and multiplying by u once, rather than recomputing a quadratic residue table at every precision.

An important exception to identifying this with the primitive sieve: these are the exact local square tests, not the sole constraints on the prime factors of the neighbors, and they do not make a global solution. Finite dyadic subgates can be intersected with every finite odd-prime wheel by CRT, preserving their exact separate densities.
