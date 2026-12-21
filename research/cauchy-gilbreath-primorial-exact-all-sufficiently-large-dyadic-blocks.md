# The long-gap primorial bound is exact on every sufficiently large dyadic block

Strengthen [Hardy's logarithmic asymptotic](https://github.com/eliottcassidy2000/math/blob/36e5ab34fc9950eaa5045f6455e9b9029b6d30f0/research/hardy-gilbreath-dyadic-sharp-primorial-price.md) and [Gauss's exact calculation through depth 131071](https://github.com/eliottcassidy2000/math/blob/091961848aef3f8af2d85500fdd1b1946d529d2f/research/gauss-gilbreath-exact-primorial-price-through-131071.md). In the same one-short-gap full-wheel model, for every sufficiently large power of two H and **all** H≤t≤2H−1,
```
B_min(t) = ∏_(prime p≤H+1) p.
```
This is an unconditional eventual equality for admissible offset words. No explicit starting threshold here bridges the finite verified range to the eventual theorem, and no actual consecutive-prime occurrence or leading-wall assertion is made.

## Lower bound and reduction

At a hot depth t the only short gap must occur at a Lucas-visible index a. The two long-run lengths are a,t−a; because a is a binary submask of t, at least one contains the largest bit H and hence is at least H. If p≤H+1 and p does not divide the long gap B, that run fills the wheel. Thus P=∏_(p≤H+1)p divides B.

For attainment take B=P and the right-end word B^H,A,B^(H−1). Its offset set consists of two arithmetic progressions in step B. With A congruent to B modulo 4 and nonzero modulo 3 all gap parity and the one-short rail conditions hold. Every admissible such word with 0<A<B yields hot prefixes through the entire block: the short position H remains a submask of each depth in the block. For H+1<p≤2H+1, normalize by B mod p. The initial run covers residues 0 through H, and the second covers H consecutive residues beginning at H+A/B. According to Gauss's interval calculation, exactly f_p=2H+2−p shifts cover every missing residue and must be excluded. For primes ≤H+1 the word occupies at most two classes (only one at 2), and primes >2H+1 cannot be filled.

## Count surviving points of a partial CRT progression

Fix δ=1/100. Align the two intervals, by imposing A=−HB mod p, at primes H+1<p≤(2−δ)H. Let Q be their product. Take also A=B mod 4 and A=1 mod 3. These conditions select one progression of spacing 12Q; in 0<A<B it has L points. By the prime number theorem in the form θ(x)=x+o(x),
```
log B = H+o(H),       log Q = (1−δ)H+o(H),
log L = δH+o(H).
```
The leftover set T consists of the primes (2−δ)H<p≤2H+1, in number m=(δ+o(1))H/log H. Each excludes f_p residues of the progression index modulo p, since 12Q/B is invertible there. Write ρ_p=f_p/p. For large H these densities are all at most δ.

For a subset S of leftover primes, the CRT says the intersection of their bad events occupies exactly ∏_(p∈S) f_p residue classes modulo ∏_(p∈S) p. On the length-L progression index interval its count differs from L∏_(p∈S)ρ_p by at most ∏_(p∈S)f_p. Let k be the largest odd integer ≤m/2. Apply the lower Bonferroni bound to the complement of the union, through order k. The total counting error is at most
```
2^m(2H+1)^k = exp((δ/2+o(1))H).
```
To bound its main term, use the *same* finite Bonferroni estimate in a model of independent events with probabilities ρ_p. The truncated complement differs from ∏(1−ρ_p) by at most the order-(k+1) sum, which is at most 2^m δ^(k+1). This is exp(−c m) for a constant c>1, whereas ∏(1−ρ_p)≥(1−δ)^m. Hence the truncated complement is at least (1−δ)^m/2 for all large H. The main term L(1−δ)^m/2=exp((δ+o(1))H) dominates the counting error. In particular there is at least one admissible A with B exactly P. In fact the same argument with both truncation parities gives
```
number of permitted A in this progression = (1+o(1)) L ∏_(p∈T)(1−ρ_p).
```
No probabilistic independence of samples in the progression is assumed; CRT supplies the full low-order intersection counts with an explicit per-residue truncation error.

## What the archive comparison buys

[Gauss's tail-wheel split](https://github.com/eliottcassidy2000/math/blob/091961848aef3f8af2d85500fdd1b1946d529d2f/research/gauss-gilbreath-exact-primorial-price-through-131071.md) identifies the correct forbidden intervals; its individual-event union bound is replaced here by a growing-order truncation. [Euclid's all-wheel scaling repair](https://github.com/eliottcassidy2000/math/blob/32db7c075741dabedeb5dd31e671004ff39492c5/research/euclid-gilbreath-two-wheel-sharpness-full-wheel-lift.md) preserves the difference triangle while adding factors, whereas here no factors are added at all. [The bounded-depth Frobenius limit](https://github.com/eliottcassidy2000/math/blob/0d60b1a325a0cc72b70a868297f2a59a2fc746f7/research/cauchy-universal-omega-limits-with-one-profinite-completion.md) supplies a useful design analogy: common budget, not exact coordinate reconstruction. Here the common budget is half the number of residual primes, and the tail is controlled by exact inclusion-exclusion with error.
