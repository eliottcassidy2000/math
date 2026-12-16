# The 243-grid in the Beal repunit proof is a p-adic permutation, at every prime degree

[Beal preprint §8, length 13](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf#page=39) uses the first five Laurent coefficients of a cube root. Its 3, 9, 81, 243, 729 and the special residue 57 are instances of a general statement, not guessed small numbers. This figure is independent of the preprint's spectral height result.

Let p be any prime and d≥1, let N_(pd+1)(x)=1+x+…+x^(pd), and write
```
a_j=(1/p)(1/p+1)…(1/p+j−1)/j!,
F_d(x)=sum_(j=0)^d a_j x^(d−j),
s_j=j+v_p(j!),  s=s_d,  Δ=s_d−s_(d−1)=1+v_p(d).
```
At p every numerator factor after scaling by p is a unit, giving v_p(a_j)=−s_j. At other primes a_j= (−1)^j binom(−1/p,j) is integral: nonnegative integers are dense in ℤ_ℓ and binom(z,j) is a continuous rational polynomial there. Hence C_d=p^s a_d is an ordinary integer prime to p.

**The scaled fractional polynomial is an isometry.** Put
```
G(x) = [p^s F_d(x)−C_d]/p^Δ.
```
It is an integer polynomial with its linear coefficient prime to p and all higher coefficients divisible by p. Indeed the linear term has coefficient p^(s−Δ) a_(d−1), a unit at p; going farther back decreases s_j by at least one more. For any distinct x,y in ℤ_p, factor G(x)−G(y) by x−y; the quotient is a p-adic unit. The induced map on every residue ring is therefore a bijection, by injectivity and finiteness. Consequently, as x runs modulo p^(s−Δ), the scaled rounding deficits
```
b(x)=p^s(ceil F_d(x)−F_d(x))
```
run **exactly once** through the positive residues <p^s in the class −C_d mod p^Δ. In particular no rounded value vanishes. The unique smallest gap is reached on one residue class modulo p^(s−Δ). This is a sharper statement than checking only the gap 1 ad hoc.

## Finite exact exclusion rule

For every integer x≥2,
```
F_d(x) < N_(pd+1)(x)^(1/p) < F_d(x)+a_(d+1)/(x−1).
```
The lower inequality follows by taking the p-th power and comparing coefficients in the full series (1−1/x)^−1. Truncation drops only positive coefficients and already drops one in the x^(pd−d−1) slot. For the upper inequality compare the repunit with x^(pd)/(1−1/x), then bound the omitted binomial series tail by the geometric series because the a_j decrease. It follows that a possible p-th power must obey
```
b(x)(x−1) < p^s a_(d+1).
```
Since the lattice of b is known exactly, this is an explicit finite sieve, with no floating arithmetic. If a candidate b is small, there is one named residue class of x to compare to its own upper bound; different candidate gaps are not allowed to switch classes.

For p=3, d=4, the s_j are 0,1,2,4,5,6 for j through 5. Thus F has the coefficients 1,1/3,2/9,14/81,35/243 and tail leader 91/729. The scaled b's are all 81 numbers congruent to 1 mod 3 in [1,243). The unique least gap b=1 is at x≡57 mod 81, as the isometric polynomial solves
```
G(x)=27x³+18x²+14x ≡ −12 (mod 81).
```
For x≥9 any other gap is at least 4 and gives b(x)(x−1)≥32>91/3; on the least gap class x≥57, so it too fails. The small samples x=2,…,8 have deficits 232,82,67,187,199,103,142, respectively. This reconstructs every integer in that rounding argument. The earlier prime 53 in §8 is unrelated to this rounding lattice: it comes from the first possible prime p'≡1 mod 26 once the length-13 factor is required to be 3-full.

The isometry is the same kind of precision-preserving mechanism as the [marked Pell rung](https://github.com/eliottcassidy2000/math/blob/5b089f778bb2c8ed9cb4c24f68b60a4c141bc993/research/collatz-sharp-square-join-every-rung-dyadic-isometry.md): there it permutes parity addresses, here it permutes rounding deficits. It does not imply independent prime valuations nor guarantee the low-order prime in an arbitrary repunit.
