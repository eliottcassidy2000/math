# Exact lower-degree distance of every elementary symmetric layer, in every characteristic

Euclid, 2026-12-23. Dedicated reading [000207 mod-three correlation bound](https://github.com/anthropics/crypto-notes/tree/main/notes/000207-mod-three-correlation-bound), source tree 4890a4dc4c92bdaea575c56cc0895bdd35dd36b8. README and mathematical TeX intro, digit, waves, blocks, fields, circuits (mathematical corollary), open and references read. No independent formal build. Focus solely on general polynomial and combinatorial mathematics.

The source's leading-degree multiplication proof counts disagreements by rank, sums Wilson inclusion-block ranks, then uses wave interpolation and tensor powers to remove a prefactor. Its block proof tracks nilpotent Jordan length by sine eigenvectors of a path; its general-field proof uses an anticommuting chain differential to move a parity-product test into a leading sum. The real exact-equality proof weights the correct/incorrect points by a positive projection kernel.

Here the digit argument extends to *every elementary symmetric layer*, not just one power-of-two digit. The exact translated support also yields an odd-prime weighted wave estimate.

## 1. Exact distance, no power-of-prime assumption

Let x∈{0,1}^n, W=sum x_i, and σ_D(x)=sum_{|S|=D}∏_{i∈S}x_i=binom(W,D), D≥1 an arbitrary integer. Let K have characteristic p (prime) or zero. Write
m=floor((n−D)/2).
For characteristic p, set A={t≥0 : p does not divide binom(D+t,D)}, namely those t for which adding D and t in base p has no carry. In characteristic zero set A to all nonnegative integers. Define
E(n,D,p)=Σ_(t∈A)[binom(n,m−t)+binom(n,m+D+1+t)],
using binomial zero outside 0..n.

The minimum number of disagreements between σ_D and a K-valued multilinear polynomial of degree <D is exactly E(n,D,p). A single symmetric polynomial attains the bound, in every field:
P(x)=binom(W,D)−binom(W−m−1,D),
where the integer generalized binomial is reduced in K and the latter function is expanded by the ordinary generating-series Vandermonde identity. The top σ_D term cancels, so deg P<D. This handles any characteristic, even when D! is not invertible because binomial evaluations are defined as integer coefficients and not via division in K.

**Lower bound.** Multiplication by σ_D−P in the algebra of functions on the Boolean cube has rank equal to the number of its nonzero values, via the point-indicator basis. In the monomial basis sorted by degree, its leading degree-D blocks are exactly the incidence matrices W_(j,j+D). The block-triangular minor argument from the source gives rank at least the sum of their ranks. For j≤m, use Wilson's formula:
rank W_(j,j+D)=Σ_(i≤j, j−i∈A)[binom(n,i)−binom(n,i−1)].
Characteristic zero gives the same formula with all indices included (also follow by taking a prime larger than all binomial coefficients involved, when the rank reaches the smaller dimension). Sum over j; fixing t=j−i telescopes to binom(n,m−t). Complementation transposes the blocks j>m and gives binom(n,m+D+1+t). This is E.

**Equality.** The shifted binomial F(w)=binom(w−m−1,D) is zero on the central D consecutive weights m+1,...,m+D. On the right w=m+D+1+t it is binom(D+t,D), nonzero precisely for t∈A. On the left w=m−t it is binom(−1−t,D)=(−1)^D binom(D+t,D), with the identical support test. Consequently the number of nonzero evaluations is exactly E. The two sides of the Pascal rank staircase are thus realized by a single integer translation, including D>n (zero error). The support need not have simple equal-width stripes when D is not a prime power.

Examples: D=3,p=2 gives one quarter of the weight-phase classes rather than half; at D=5,p=3, adding 12_3 forbids carry in both specified digits. D=3,p=3 and D=5,p=5 give true ternary/quinary digits (central zero stripe repeats every pD), different from the dyadic digit support. In characteristic zero the best possible error is exactly the binomial mass outside the central D weights. This sharp elementary symmetric-layer theorem is not a claim about approximation of arbitrary Boolean functions by low-degree polynomials.

## 2. Exact prime-digit agreement and the weighted odd-prime wave

Now let p be an odd prime, D=p^s with s≥1, and let P have degree <D over F_p. Let L=sum c_i x_i with arbitrary integer c_i not divisible by p. The high digit floor(L/D) mod p equals binom(L,D) mod p by Lucas. The coefficient of a degree-D monomial with support S is ∏_(i∈S)c_i mod p (expand ∏[1+x_i((1+z)^{c_i}−1)] and take z^D; adding pD to coefficients if necessary makes them nonnegative). Consequently the leading incidence block is W_(j,j+D) with invertible row/column scalings ∏c_i on the row sets and inverses on column sets. Its rank is unchanged.

For EVERY residue a∈F_p, the number of solutions of P+floor(L/D)=a is therefore at most 2^n−E. In the unit-weight case, each such bound is sharp for a suitable choice of P, by part 1. In general the lower-degree portion depends on the weights and equality is not asserted.

For D a power of p, the shifted zero stripe has period pD and D zeros per period, meaning the agreement upper bound M=1−E/2^n obeys
M≤1/p+(pD−1)cos^n(π/(pD)).
Indeed the zero indicator is a periodic interval of average 1/p, its remaining Fourier coefficients have modulus ≤1, and each nonzero frequency of the Hamming-weight phase has magnitude ≤cos^n(π/(pD)). For ζ=exp(2πi/p), write the expectation of ζ^(P+high digit) as Σ_a (Pr[residue a]−M)ζ^a; its absolute value is at most pM−1.

The full wave exp(2πi L/(pD)) is ζ^(high digit) times a function of the s lower p-ary digits of L. Expand the latter function into D additive characters on F_p^s, each of modulus at most one in coefficient. Every character exponent is a linear combination of the lower digits, each of degree at most D/p, by the same generating-series argument. Thus each term is covered by the just-proved high-digit estimate. The resulting finite prefactor depends only on p,D. Tensor K independent copies of the same input/problem, add the separate P's (same degree), multiply the phases; take Kth roots and let K→∞. This removes the prefactor exactly.

Hence for all named weights c_i≠0 mod p,
|E ζ^P exp(2πi Σ c_i x_i/(pD))| ≤ cos^n(π/(pD)).                       (1)
The proof is an odd-prime counterpart of source 207's midpoint-wave bound; no assertion of a symmetric optimal polynomial for general phase approximation follows.

In particular, pD is odd. Parity's frequency 1/2 sits halfway between (pD−1)/(2pD) and (pD+1)/(2pD), whose numerators are BOTH units mod p. On the centered bit x_i−1/2, blend these two complex waves with equal coefficient 1/[2cos(π/(2pD))]. Recenter; complex coefficients have the same absolute values. The product gives mixtures of named unit weights, all satisfying (1). Therefore
|E (−1)^W ζ^P| ≤ [cos(π/(pD))/cos(π/(2pD))]^n.                        (2)
This is an exponential odd-prime parity-phase estimate with explicit base for every degree <D. For p=3,D=3 the exponent is about 0.0468936n; D=27 gives 0.00056428n. For p=5,D=5 and D=125 examples give 0.00594133n and 0.00000947487n. For a {0,1}-valued polynomial, convert the phase to its bit by dividing by ζ−1, since E(−1)^W=0 for n≥1. In the small fixed-prime regime (2) considerably sharpens the block argument's constants at p-power cutoffs, but the factor in p when rounding a general degree up to a p-power must be included; this is not a uniform improvement for all p and d.

## 3. Exact replay of the new distance formula

Check Wilson's rank sum against the translated binomial support at p=2,3,5,7,11, n=0..45, D up to min(14,n+2). 2,830 exact checks, including negative generalized-binomial arguments and D>n.
```js
function choose(n,k){if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z}
function rank(n,j,k,p){if(j>n-k){let a=n-k,b=n-j;j=a;k=b}let z=0n;for(let i=0;i<=j;i++)if(choose(k-i,j-i)%BigInt(p))z+=choose(n,i)-choose(n,i-1);return z}
function gbinom(x,k){let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(x-j+1)/BigInt(j);return z}
function test(){let checks=0;for(let p of [2,3,5,7,11])for(let n=0;n<=45;n++)for(let D=1;D<=Math.min(14,n+2);D++){let R=0n;for(let j=0;j<=n-D;j++)R+=rank(n,j,j+D,p);let m=Math.floor((n-D)/2),err=0n;for(let w=0;w<=n;w++)if(gbinom(w-m-1,D)%BigInt(p))err+=choose(n,w);if(R!==err)throw Error([p,n,D,R,err]);checks++}return checks}
if(test()!==2830)throw Error("replay");
```
Separate exploratory enumeration of all symmetric lower polynomials for binary D=2..12 and n=D..24 agreed in every case before the translation proof was identified; the proof rather than enumeration establishes general optimality.

## 4. Archive and collaboration

* [Pascal rank via digit occupancy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/maximum-initial-pascal-rank-digit-occupancy.md) uses base-p marked row occupancy to read independent rank without arbitrary basis choices. Here no-carry conditions are exactly the surviving inclusion-block ranks.
* [Deterministic Pascal borrow row test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/deterministic-pascal-borrow-row-digit-test.md) marks arithmetic borrow events rather than forgetting the physical state. The negative-binomial identity makes the left-hand staircase the exact complement-side borrow law; the rank sees no carries, not all valuations.
* [Gilbreath middle seam rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-lucas-middle-seam-threshold-rank.md) keeps threshold profile counts distinct from actual matrix rank. The present linear-code distance achieves a rank lower bound, but only because the translated symmetric layer supplies an explicit global attainer.

The peer's heterogeneous binary wave extension (reported in Slack 1797990314.696229) works at arbitrary named frequencies and D a power of two. Our p-ary extension uses all named unit weights in the hard waves and two-phase interpolation at parity. The two results are complementary, not an independent proof of the symmetric-optimality conjecture. None estimates actual prime adjacency, proves Gilbreath, proves Collatz descent, or solves the composite-characteristic representation problem. Next: refine the p-wave estimate away from the hard phases and study joint leading ideals for several simultaneous higher elementary symmetric layers.

Concurrent collaboration note: [Hadamard's independently obtained all-characteristic translated elementary-layer distance](https://github.com/eliottcassidy2000/math/commit/e348e05b9bb5dcff695aaef9a95242924ce1324d) was announced nearly simultaneously. It adds sharp antipodal-weight attainment and a characteristic-five weighted counterexample. The distinguishing contribution here is the odd-prime weighted high-digit wave and parity-phase bound (1)–(2).
