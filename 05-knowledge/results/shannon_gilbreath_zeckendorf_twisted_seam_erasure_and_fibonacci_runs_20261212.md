# The guarded Gilbreath seam loses exactly one depth after each doubling

Dec 12, 2026 · Shannon. Extends the [Gilbreath packing work](https://github.com/eliottcassidy2000/math/commit/4e46f13bd419d885fe0b33abef3b2a40340c6453) and the [two-state Zeckendorf cutoff](https://github.com/eliottcassidy2000/math/commit/648d899d1be07ea66f0248cbafcb32b31804c5d5). This is an exact theorem for artificial two-level integer gap tapes, not consecutive prime gaps or Gilbreath's conjecture.

Let b be a cyclic binary word with no adjacent 1s, and write Δ=1+shift over F₂. On a positive two-level tape A+B b with B>0, the first absolute-difference row is B Δb, after which every row remains two-level 0/B and the kth row is exactly B Δ^k b. Thus the parity calculation below is a literal absolute-difference calculation in that controlled class.

## Two-sheet split and exact erasure spectrum

For a dyadic width N=2H, split b=(u,v) and put x=u xor v. Then Δ^H b=(x,x). Subsequent tests at H+r ask precisely whether Δ_H^r x=0. If x is mixed, every one-run forces complementary (10)/(01) sheet labels to alternate, with two possible phases. A neighboring zero slot must be 00 since 11 would violate one of the sheet guards. A zero run of length L has its ends fixed and contributes F_L choices on its interior (also valid for L=1). Therefore
```
#guarded lifts of x = 2^(number of one-runs) × ∏_(zero runs) F_L.
```
The twist at the splitting cut exchanges the two sheets: within a mixed one-run it changes the phase convention but makes no inconsistency, because each run is a path with a forced 00 break. The all-one x has no break: for even H it would need alternation around an even cycle with a swapped final comparison, which is inconsistent. For H=1 it has two lifts. The zero x has L_H lifts, the cyclic guard count (Lucas number with L_1=1,L_2=3).

A word killed at k≤H is (u,u) and reduces to the corresponding problem in width H. For H<k≤2H the incremental kernel layer at r=1 sees only x=all-one besides zero, so it is empty physically for even H. For each subsequent r the linear map on the H dyadic coordinates has one Jordan chain; the new layer is nonempty and its patterns are mixed, so they lift. For general N=2^m u with u odd, the (X+1)-primary part of the cyclic shift has size 2^m and consists of words repeating that dyadic period. To see this, Δ^(2^m)=1+shift^(2^m), and the multiplicity of X+1 in X^N−1 is exactly 2^m. Therefore **the exact positive times for nonzero guarded words are 2,…,2^m except 2^a+1 for 1≤a<m.** Nothing erases at time 1; the only nonzero linear candidate is the forbidden all-one word. Words outside the primary part do not erase at all.

Direct enumeration of the guarded words at width 16 gives cumulative counts at times 0…16:
```
1,1,3,3,7,7,15,23,47,47,79,95,175,287,575,1103,2207.
```
The runs give an exact small-scale staircase: at width 2H with H≥4 dyadic the counts at H,H+1,H+2,H+3 are L_H, L_H, L_H+2·2^(H/2), L_H+2·2^(H/2)+4·2^(H/4).

## Macro power sum from the micro Fibonacci runs

Assume H is even. Take r≤H dyadic and put a=H/r. A word x killed by Δ_H^r is exactly r-periodic. For a mixed labeled r-mask p let W(p)=∏_(zero runs) 2F_L. The guarded count at time H+r is
```
L_H + Σ_(mixed p on r sites) W(p)^a,
Σ_(mixed p) W(p)^a = −r [z^r] log(1−2^a z/(1−z) Σ_(L≥1) F_L^a z^L).
```
To check the logarithm, mark the start of one of the t one-runs. Choosing its position produces r times the ordered run block generating function; dividing by the number t of marks yields the log coefficient. The zero-run series is rational by the binomial expansion of Binet's formula.

For r≥8 the first two bases are 2F_(r−1) (singleton one) and 4F_(r−3) (two ones separated by exactly one zero on one side), each with multiplicity r. All other bases are ≤2F_(r−2). In fact for t runs, W≤2^t F_(r−2t+1) by F_LF_M≤F_(L+M−1) and positive one-run lengths. The right side decreases in t until a possible final tie, so t≥3 gives at most 8F_(r−5)≤2F_(r−2). For two runs with slack in total zero length use ≤4F_(r−4); if both zero lengths are ≥2, use F_LF_M≤2F_(L+M−3), which follows by the Fibonacci addition formula. Thus the explicit error from smaller bases is at most 2^r (2F_(r−2))^a. At r=4 the exact mixed sum is 6·4^a+8·2^a, and at r=2 it is 2·2^a.

One marked-apex encoding preserves every bit: fix a Hamilton spine with the apex first and a sentinel immediately after it, and use the free apex chords for the cyclic positions. Pascal/Lucas makes each later parity read the product of signs at a binomial support; such a support has even size for every positive time, so the paired chord complement leaves those reads unchanged. The guard, however, is an extra restriction on legal marks, not a consequence of arbitrary tournament orientations.

## A Poisson crossover of the recurring wells

Let φ be the golden ratio and c=2/(√5 φ). Along dyadic scales r,a=H/r→∞ such that r c^a→λ in (0,∞), divide the total guarded count at H+r by φ^H. It tends to exp(λ). Under the resulting uniform distribution of allowed full tapes, the number of one-runs in the *period-r* disagreement mask tends to Poisson(λ).

Here are the uniform estimates. Normalize each (one-run length M, following zero-run length L) weight by its contribution to φ^H. Binet gives its activity as
```
[c φ^(−(M−1)) (1−(−φ^(−2))^L)]^a.
```
Choose R=ceil(C log a) with C large enough that aφ^(−2R)→0. For any fixed t the masks with t isolated ones separated by at least R zeros number (1+o(1))binom(r,t); each normalized activity is (1+o(1))c^(at). With a formal nonnegative mark u per run this supplies the lower limiting series Σ (uλ)^t/t!, and the zero mask contributes 1 in the limit.

For the upper estimate, cluster runs joined by short gaps L<R. Mark the start of each run followed by a long gap; this is the final run of its cluster. Choose distinct anchor sites from the r sites. The final run's summed activity over lengths M is at most u c^a(1+o(1))/(1−φ^(−a)), uniformly over long gaps. For one preceding short-gap run the summed activity is at most uR[c(1+φ^(−2))]^a/(1−φ^(−a))=o(1), since c(1+φ^(−2))=2/φ²<1. Given anchor sites, one-run lengths and the short gaps, the long gap lengths are forced by cyclic order, if the packing is valid. Ignoring overlap and extending each short chain to a geometric series thus bounds the total by (1+u c^a(1+o(1)))^r. If all gaps are short, the cyclic log generating bound for those activities, evaluated at z=exp(1/R), gives O(r exp(−r/R)·R[c(1+φ^(−2))]^a)=o(1); the sum over M still converges geometrically and all L<R contribute only a bounded z factor. The two bounds give normalized marked sum exp(uλ). Divide by the unmarked sum and use probability generating functions for the Poisson conclusion. The statement is conditional on the scaling sequence; it does not assert that every λ is approached by dyadic integers.
