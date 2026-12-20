# Half the protected wheel fits in the fifth Pell prefix

[Gauss's partial fifth-arm theorem](https://github.com/eliottcassidy2000/math/blob/3113ccdf2b782469c2a9022163fb211f94019163/research/gauss-gilbreath-pell-partial-fifth-ramp-unbounded.md) budgets one hole for every new site and obtains (1/16−o(1)) log log H extras. Keep the *first hitting index* at the bad collisions, as in [Hadamard's odd-prime cutoff](https://github.com/eliottcassidy2000/math/blob/8ee429fea17fd68b92fa3e845bf89f38a0657379/research/hadamard-gilbreath-fifth-traversal-odd-prefix-cutoff.md). For all sufficiently large wheel bounds B, explicit negative-Pell caps with J≡1 at every odd p≤B admit
```
K = floor(B/2 − A sqrt(B) log B)
```
extra gaps for an absolute constant A. Moreover the natural Pell return exponent has log-cost o(B). In particular one can arrange **K/log log H → ∞** while retaining the same turn and the apex H−2 at depth 4H−7+K.

## Large primes: two different tests

As usual H=J+1 and C=8J²+2, E=8(J²−1); the five discriminants are z,C−z,z−E,C+E−z,z−2E. At p≤B the fifth repeats the first, as in the previous constructions. At p>B the Pell identities make all old opposite-sign collisions harmless. The fifth has only one new possibly incompatible opposite-sign collision, C=2E with p≡3 mod 4; its other opposite-sign collision would require C=E, impossible for p>5. In the absence of the new incompatibility, collapse compatible duplicates and use the complete [Weil estimate](https://web.math.princeton.edu/~nalon/PDFS/aghp4.pdf#page=9) on the distinct linear factors. With at most five roots this gives more than one common nonsquare phase for all sufficiently large p, enough to avoid the separate initial position too. It therefore handles even the entire fifth image at these primes.

At a bad collision, C=2E forces (C,E)=(20,10). Set z=20+W, where W=(2j+1)² and K<j≤(p−3)/2. These j have nonzero W and lie in the injective half-interval for the square parameter, so W was not visited by the fifth prefix j=1,…,K. The old second discriminant is −W, automatically a nonsquare since p≡3 mod 4. The other three old discriminants are
```
(2j+1)²+20,       (2j+1)²+10,       10−(2j+1)².
```
Over primes p>B these three polynomials are separable with disjoint roots (exclude divisors of the three constants, their differences and 2). Every nonempty product has degree ≤6 and at least one simple root. Completing interval sums using the [mixed character estimate of Mauduit–Sárközy, Lemma 1](https://bibliotekanauki.pl/articles/1390835.pdf#page=10) gives O(sqrt(p) log p) for each of the seven sums of the quadratic character of those products: the complete Fourier coefficients are O(sqrt(p)), and an interval has Fourier ℓ¹ norm O(log p) in the normalized convention. Removing roots costs O(1). Hence the number of passing j in any interval I is
```
|I|/8 + O(sqrt(p) log p)
```
with an absolute constant. Choose A large enough. The function p/2−A sqrt(p) log p is increasing for all sufficiently large p, so for p>B the displayed interval beyond K contains more than one passing j. Distinct j give distinct z, so one cannot lose them all to the separate initial position. This is why a fifth prefix can go almost halfway around the protected wheel, although the saturated fifth image is forbidden.

## The Pell return costs subexponentially in the wheel bound

Take T to be the least common multiple of the orders of 3+2√2 at all odd p≤B, and take (u+J√2)=(1+√2)(3+2√2)^T. Each order divides one of p−1 and p+1, as in Gauss's construction. It follows immediately that T divides 2·lcm(1,…,floor((B+1)/2)), already giving log T≤(1/2+o(1))B.

In fact log T=o(B). Fix ε>0 and first count prime factors q≤εB of T. Their degree-one contribution is at most θ(εB)=(ε+o(1))B, and **all** contributions of higher powers of primes with q^e≤B+1 are O(sqrt(B) log B). If q>εB divides T, then some p≤B is hq+1 or hq−1 with 1≤h≤2/ε for B sufficiently large. For each fixed h and sign the total log-weight of such primes q≤B is o(B): for any fixed finite set of primes ℓ not dividing h, prime q must avoid one of the ℓ−1 unit residues for which hq±1=0 mod ℓ, apart from finitely many cases hq±1=ℓ or q=ℓ. The prime number theorem in fixed arithmetic progressions bounds the normalized log-weight by the product of (1−1/(ℓ−1)) over this finite set. The product tends to zero as the set grows, by divergence of the prime reciprocal sum. A finite union over h and signs is still o(B), then ε tends to zero. Thus log log H≤log T+O(1)=o(B), whereas K∼B/2. The cap grows and J>K+1 since J−1 is a nonzero multiple of the protected odd primorial.

The first difference row and the single spike in row two are unchanged by these added gaps, so the later left apex is still H−2. The improvement concerns all-prime-admissible templates in the same-turn chart, not actual paired or consecutive-prime runs.

Archive transfers: [first-hit endpoint cones](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) keep the index instead of saturating its image; [the exact single-shift criterion](https://github.com/eliottcassidy2000/math/blob/c57add6edd71af91448170b95061ca734d799a56/research/gilbreath-joint-triangular-ramp-all-prime-shift-classification.md) distinguishes harmless duplicated tests from opposite signed collisions; [the marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) emphasizes holding the chart fixed while measuring its extra reach.
