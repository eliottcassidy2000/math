# Global labelling removes the error-alphabet restriction at the stronger sparse-edit exponent

Improves the [shared-curvature sparse-edit bound](https://github.com/eliottcassidy2000/math/blob/6c7ef51f8f439ff6ee09024818e70162c77c900c/research/gilbreath-sparse-edits-shared-curvature-prime-block-bound.md). The clean blocks need not be consecutive for the first height estimate: they all take their values from **one progression indexed by their original global block labels**. This recovers [the stronger fixed-alphabet exponent](https://github.com/eliottcassidy2000/abstract-structures/blob/11512e65724bc85377a4ffb1e927a21a1e86b07f/abstract-concepts/gilbreath-unconditional-sparse-edit-height-bound.md) without bounding the error alphabet or magnitudes.

Let A=p_i, choose b<=log^B A, and consider K consecutive non-overlapping b-prime blocks, with actual positive sums G_j. Suppose G_j=S+jD except on at most s<=A^sigma indices, with fixed 0<=sigma<theta=21/40. Constants depend on B,sigma,epsilon. If D!=0 then
```
K = O( s+1 + min( A^(21/80+epsilon), A^(61/240+epsilon)(s+1)^(2/3) ) ).
```
With D=0 the bound is O((s+1) log A). Hence a uniform exponent allowing D=0 is
```
max( sigma, min(21/80, 61/240+2sigma/3) ) + epsilon.
```
This improves the earlier min(61/240+5sigma/6,21/80+sigma/2) when the discarded block budget is nontrivial, and shows why the global labels must be retained.

## The missing shared height inequality

Take a prefix of L blocks, with L>2s+2 and bL=o(A^theta/log A). By the same [Baker–Harman–Pintz prime-count in a short interval](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf) used in the prior proof, every endpoint of this prefix lies in [A,A+A^theta]. Put M=#good indices, so M>=L−s>L/2. Order those indices in increasing order if D>0 and decreasing order if D<0. Their positive values, as a list, rise by at least |D| at each step since distinct integer indices differ by at least one. Thus
```
A^theta >= sum_(good j) (S+jD) >= M + |D| M(M−1)/2.
```
The earlier calculation summed within unedited stretches and lost a factor up to s+1. In the common progression that loss is unnecessary. Also each good value is at most its mean plus |D|(L−1), hence all good values are O(A^theta/L), not merely the first value of the longest stretch bounded using its shorter length. We get |D|=O(A^theta/L²). Since D is a nonzero integer this already yields the first cap once L is a sufficiently large multiple of A^(theta/2) and s.

## Splitting after the height estimate, on any longest clean stretch

The longest uninterrupted stretch has length m>=M/(s+1). Reindex its actual endpoints starting at A' and let S' be its first block total. The endpoint polynomial is A'+S'j+D binom(j,2) and its discriminant in Fermat's normalization is (2S'−D)²−8DA'. By the previous bound,
```
|Delta| = O(A^(1+theta)/L²).
```
The square term has smaller exponent since theta<1. If the discriminant is square (including zero), an odd prime O(log A) off 2D has a root by the primorial argument. If it is nonsquare, apply [Pollack's small splitting-prime supply](https://arxiv.org/pdf/1508.05035) in the form used in [Fermat's proof](https://github.com/eliottcassidy2000/math/blob/72c0036ad82d82387c3220848ac5b389100703f0/research/fermat-adaptive-quadratic-prime-block-runs-uniform-bounds.md): pad the character modulus by a small fixed power of A using powers of two when needed; the bound A^(1+theta)/L² permits this for L in the short-interval range. Many more than O(log A) residue primes are supplied; remove the primes dividing 2D. For arbitrary fixed eta>0 there is such a prime of size O((A^(1+theta)/L²)^(1/4+eta)). A complete period in the longest stretch would force an actual prime endpoint divisible by this smaller prime, so
```
L/(s+1) = O((A^(1+theta)/L²)^(1/4+eta)).
```
Solving gives the stated second cap with epsilon by choosing eta sufficiently small. In either cap, use a test L that is a large constant times (s+1) plus the cap term if K allows it. For the second cap when that test length is not inside the short-interval range, the first cap is already smaller. For the first cap the test is inside because sigma<theta, theta/2<theta, and b is polylogarithmic. When D=0, a clean stretch has constant positive slope and a root modulo an odd prime O(log A) not dividing it; a test prefix of O((s+1)log A) remains in the short interval and supplies the contradiction. This handles arbitrary edited values, not just a fixed alphabet.

At sigma=1/100, for example, the exponent improves from 21/80 to 313/1200 before epsilon. The two branches for D!=0 cross at sigma=1/80.

Archive lenses: [Zeckendorf/Ostrowski basis minimization](https://github.com/eliottcassidy2000/math/commit/1f2165fa155628abb202a054c11ec5614d3bba18) keeps the original index labels after skipping positions; [shared cyclotomic drift](https://github.com/eliottcassidy2000/math/commit/49b1b89b370620316fd4f465ac5c613a9c38134e) separates a common driver from local disturbances; [recursive CRT clock sources](https://github.com/eliottcassidy2000/math/commit/eb9cb0ec59f7e8e0b286dc87f63bf4f85c6ba23f) distinguish reindexed local branches from the one shared input source. A hypothetical Gilbreath wall failure has not been shown to yield the AP-of-good-blocks hypothesis.
