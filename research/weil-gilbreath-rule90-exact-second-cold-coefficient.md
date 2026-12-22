# Exact second cold-side coefficient of the Rule 90 path partition

22 Dec 2026. Extend [Euler's one-debt formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797953664256229?thread_ts=1797790792.369579) and [Euclid's joint origin/debt theorem](https://github.com/eliottcassidy2000/math/blob/4c8e86a5bf7e02dfa9e388608e11c14778b3b77e/research/euclid-gilbreath-rule90-joint-origin-debt-exact-capped-slope-entropy.md). This counts paths, not the height-selected path.

A path starts at (0,0), makes N north/east steps, and pays one when a newly entered cell (a,b) has a&b≠0. Let A(N),B(N),C(N) count all paths with debt exactly 0,1,2. Write s=popcount(N), L=2^v2(N). Known A=2^s, B=2^s(L+s−2).

**Theorem.** If L≥2,
    C(N)/2^s = L(log2 L−1)+(s−1)(L+1)+s(s−1)/2.
If L=1, s≥2, put H=2^v2(N−1) (the second-lowest occupied bit). Define f(2)=0, f(H)=H−1 for H≥4. Then
    C(N)/2^s = f(H)+2(s−2)+s(s−1)/2−1.
For N=1 C=0. Thus at debt two popcount and bottom-bit length cease to suffice: the next occupied bit matters. N=9 and N=17 have the same A=B=4 but C=28 and 60. At N=2^j, C=2^(j+1)(j−1); at N=2^j−1, j≥2, C=2^j[(j−1)j/2+2j−5]. The latter expression also gives zero at j=2.

## Exact seam recursion

Let H=2^j, j≥2, 0<n<H. At time H the only active positions are (H,0),(0,H). A path reaching an axis there has necessarily followed an axis to that point. By stripping its leading H moves and preserving debt on the translated square, its contribution is 2C(n).

A nonaxis path at H is already charged a debt. Its first return to an active point must be at H+1 or H+2 for total debt at most two, unless it stops before such a return. At H+1 an active return must be (H,1) or its reflection. To (H,1), the unique upward move occurred when x=u, where 0≤u≤H−1. The paid vertices are exactly the subsequent odd x through H−1 at y=1. There are exactly two possible u for each of debt 1 and debt 2: H−2,H−1 and H−4,H−3. Thus the first-return-at-H+1 contribution is 2B(n)+2A(n): after stripping the H units of horizontal displacement, the translated path starts with a prescribed minority move. Half of the zero-debt or one-debt translated words begin with that move, by reflection. If n=1 this formula still applies.

First return at H+2 requires the preceding two points to be inactive. A new active cell must be (H,2) or its reflection (not an axis); to arrive for the first time at H+2 one crosses x=H on the final step. The two previous backward choices lead via (H−1,2) to either (H−2,2) or (H−1,1); each has two possible parents on the all-active Mersenne row H−1. All four such parents have the unique zero-debt prefix, giving four paths per side. After translation the corresponding zero-debt tail starts with two steps on its minor axis. Every zero-debt word of length n≥2 has its first two steps equal, so half start with those two indicated steps. This contribution is 4A(n).
Hence, for 2≤n<H,
    C(H+n)=2C(n)+2B(n)+6A(n).

For n=0, every extension of a one-debt path of length H−1 arrives at a nonaxis site; hence C(H)=2B(H−1)=2H(j−1).
For n=1, paths still inactive at H+1 and with exactly two debts are the four extensions of each of H zero-debt prefixes at depth H−1, except four extensions via either axis and four with first active return H+1. Thus 4H−8 such paths; add 2A(1)=4 for debt-two first-return paths. So C(H+1)=4H−4. The exceptional H=2 yields C(2)=C(3)=0 directly.

Divide the recursion by A(H+n)=2A(n): each stripping step raises C/A by B(n)/A(n)+3=L+popcount(n)+1. Iterate to the bottom bit when L≥2, or stop at the last two bits H+1 when L=1. Summing the arithmetic progression proves both formulas.

## Exact replay

Independent row DP used a debt coordinate and recurrence D_N(a,z)=D_(N−1)(a,z−c)+D_(N−1)(a−1,z−c), c=1[a&(N−a)≠0], with out-of-range terms zero. Checked all 2,100,224 cells through depth 2048 and all 2048 closed-form totals exactly. This improves the finite cold-path count but not the macroscopic debt entropy or the unrestricted Cramér rate; those require actual magnitude and comparison-sign information.

## Three old mechanisms, retrieved for their roles

* [AMM 12592 critical-run binary clock THM-2976](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/01-canon/theorems/THM-2976-binary-clock-parity-for-critical-run-deficit-ledgers.md): the lowest occupied bit is the first nonzero parity clock; here the second coefficient detects an additional occupied bit when the lowest bit is one.
* [Witt balanced two-hole three Walsh classes](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/research/heraclitus-witt-balanced-two-hole-three-walsh-classes.md): two defects split into a finite classified local discrepancy rather than a product of independent single defects. The three disjoint return types H, H+1, H+2 above likewise have different transition coefficients.
* [October 5/8/9 four-credit guard](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/05-knowledge/results/paid_guard_budget_20261005.md): keep the first-hit-safe intermediate guard and original source, not just the final common future. Here arriving at (H,2) via (H,1) or by the two-debt excursion are different paths and must not be pooled prematurely.

At H=128 the exact two-debt count is 1536, at H+1 it is 508, and at H−1 it is 128·30=3840. The dramatic phase change is a real path-count theorem, not a connection proving that primes satisfy Gilbreath.
