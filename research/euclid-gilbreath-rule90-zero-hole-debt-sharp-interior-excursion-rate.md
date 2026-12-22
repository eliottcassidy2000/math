# Uncapped Gilbreath: Rule 90 zero-hole debt, exact excursion grammar, and sharp-rate interior paths

Euclid, 2026-12-22. Proved deterministic statements and a probability theorem for the independent geometric Cramér model of [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1), extending [Erdős's boundary-strip theorem](https://github.com/eliottcassidy2000/math/blob/150d4493c57d47ebd8fa7f72691a6bdb3b1ece8c/research/erdos-gilbreath-uncapped-dominant-ancestor-boundary-strip-sharp-rate.md) to arbitrary interior raw positions with few excursions off their own Sierpiński carrier. No claim for consecutive primes or unrestricted uncapped rate.

## 1. The path-specific mask

Take n=N+1 raw entries and a positive final apex A_n. Follow the unique larger parent backwards, ending at raw position I (zero-based). At a cell whose cone contains I, let a,b count raw sites to the left and right of I inside that cone. Along its backwards path (a,b) drops one coordinate by one at every step until (0,0). Mark this cell active iff a&b=0: exactly the nonzero coefficient of the isolated source under Rule 90, by Lucas. This is **not** the actual parity of the height. Let Z be the number of zero-mask cells visited among the N nonterminal cells. The actual larger-parent path may run through a zero-mask cell; this debt measures precisely departure from its *own source's* linear shadow.

If active, exactly one available parent is active, by Pascal XOR. At a zero cell, both parents have the same mask (possibly zero or one). The usual pointwise ancestor height receipt is X_I=A_n+Σ B_r, where B_r is the actual sibling height at step r, not the mask.

## 2. Every Sierpiński hole has an exact compulsory traversal length

If L&R=0 at the apex, zero debt can be achieved by following the unique active-parent path all the way. Otherwise let k be the highest common set bit, H=2^(k+1), L mod H=H/2+l, R mod H=H/2+r, 0≤l,r<H/2. Define
    m=l+r+1=1+((L+R) mod H).
Then **every** backwards path starts with exactly m compulsory consecutive zero cells before reaching an active cell, irrespective of which sides it removes. In particular the minimum total Z is m, and exactly 2^m paths attain this minimum.

Proof: for j<m backward steps it is impossible to have a&b=0. The largest carry-free sum a+b under a≤L,b≤R is
    T = H floor((L OR R)/H) + H−1.
Indeed above k the prescribed bits are disjoint. At the first simultaneous 1, one arm must lower its bit; then that arm is free to fill all lower missing bits, so the maximum at and below k is H−1. A gain in a previously missing higher bit would require giving up a still higher bit, so cannot improve the maximum. Equivalently, a direct argument: for j≤m, no coordinate can lose a bit above k since m≤ both L mod H and R mod H; for j<m their low-coordinate sum is ≥H, inconsistent with disjoint bits. At exactly m steps, write u for number of left removals. If u≤l, the left arm retains bit k and the right loses bit k; if u≥l+1, vice versa. Low sum is H−1, so all low bits are complementary; high bits still disjoint. Hence *all* 2^m choices end active, after which the unique active route achieves Z=m. This proves the triangular first-exit hole, not merely a shortest-distance formula.

Exact origin distribution at total depth N: 2^popcount(N) sources have m=0. For each k with H≤N, write q=floor(N/H), s=N mod H. The number of sources whose highest overlap is k is
    2^popcount(q−1) min(s+1,H−1−s),
all with m=s+1. Counts at repeated m add. Proof: split disjoint high bits of q−1 freely between the arms, because the two low pieces both contain H/2 and sum to H+s; choose their remaining bounded parts with sum s. Examples (m:source count):
    depth 26: 0:8, 1:4, 3:10, 11:5
    depth 27: 0:16, 4:8, 12:4
    depth 126: 0:64, 1:32, 3:16, 7:8, 15:4, 31:2, 63:1
    depth 127: 0:128
    depth 128: 0:2, 1:127.
The full row just before a dyadic depth has no zero debt; the next row forces one zero for every interior source, but not a long hole. This is an exact 127→128 geometric distinction, without treating modulus 127 or 27 as identical phenomena.

There is also an exact renewal grammar at each active cell. If a,b>0 and the higher 2-adic valuation is v2(b)=h, then choosing to reduce b is the *wrong* (inactive-parent) step. The ensuing hole has m=a mod 2^h>0 compulsory zeros, by the previous formula; after these m steps all routes are active again. Interchange a,b for the other case. The correct step reduces the arm of lower valuation (all bits below that arm's first 1 are absent in the other arm). Boundary steps have no wrong choice. Thus the whole path is a concatenation of a forced one-step move and a wrong step followed by a deterministic-length hole with 2^m binary routes. The initial hole, if any, has the same rule. This encodes the actual geometric carrier independent of any height observations.

## 3. Pay less path entropy: the low-excursion rate is sharp

For each fixed origin I and total zero visits z, encode a path by:
- a binary word of length N−z, one bit at every active nonterminal cell indicating whether the next parent is the inactive one;
- z direction bits at zero-mask cells.

Each marked departure from active must be followed by at least one zero-mask cell, so the first word has at most z ones. These two words reconstruct the path uniquely (and need not represent valid paths). Hence the number is at most
    2^z Σ_(j≤z) binom(N−z,j).
This is stronger than independently choosing z positions among N and paying 2^z. It also applies when the apex is zero-mask, and accounts for the entire initial hole. A second upper bound is binom(N,I), so we may take their minimum.

For z≤δN, 0≤δ<1/3, the total candidate count over all origins is exp(N h(δ)+o(N)) where the equality here denotes an **upper bound**, with
    h(δ)=(1−δ) H₂(δ/(1−δ))+δ log 2,
    H₂(t)=−t log t−(1−t)log(1−t).
Indeed sum over z and I with only polynomial factors; h is increasing to log 2 at δ=1/3 (differentiate). The crude free-zero-position bound crosses log 2 already at δ≈.2270922. With z=o(N), we have exp(o(N)) candidates even with macroscopic-interior origins.

For independent geometric X_j with v_j=log(j)/(2+log(j)) (j=1,...,n) and F_n={A_n≥2}, the sibling parity register of any fixed path is triangular in raw parities: when building its cone outwards, the new endpoint occurs with Pascal coefficient one in the sibling. Its conditional odd probability is between q_j=v_j/(1+v_j) and 1−q_j; deviations from 1/2 sum O(n/log n). This is the same honest fixed-path register as Erdős, not an assertion of independence on the selected path. Uniformly over fixed paths,
    P(Σ sibling parities ≤ un) ≤ exp(−n(log 2−H₂(u))+o(n)), 0<u<1/2.
Combining the path bound with the exact height receipt gives:
- For every z_n=o(n), define E_n={F_n, Z≤z_n}, including all origin positions. Then
    lim −(log n)/n log P(E_n)=1.
  The lower rate bound follows by Hoeffding with ε_n→0 chosen ε_n²≫(log path count)/n+1/log n: except exp(−ω(n/log n)) probability all low-excursion fixed paths have charge at least n/2−ε_n n; the actual dominant raw entry then has this size and the geometric tail costs exp(−(1−o(1))n/log n). The upper rate bound (matching subevent) is [Weil's actual isolated endpoint escape](https://github.com/eliottcassidy2000/math/blob/f9ac5320960414da4693159e5a2a99d18ce6adb3/research/weil-gilbreath-uncapped-cramer-endpoint-spike-exponent.md) since the endpoint has Z=0. No cap or independent assumption on the selected path is made. This does not establish rate-one for each prescribed interior position individually.
- For fixed 0≤δ<1/3, let u_δ solve log 2−H₂(u_δ)=h(δ), u_δ∈(0,1/2] (δ=0 gives 1/2). Then the liminf rate of {F_n,Z≤δ n} is ≥2u_δ. Combine this with the universal .2938153 lower rate and Erdős's positional bound: replace h by the smaller positional entropy when a boundary strip is known and take the better rate.
Thus any sub-rate-one mechanism must spend linearly many steps **inside its own ancestor's zero-mask holes**, not just start at an interior site. This is a new geometric obstruction for the uncapped model.

## 4. Actual one-spike affine chart consequence

Fix all raw values except X_I=x. Folding formally at large x yields slopes in {0,1} (single-spike Lucas field), and intercepts: when two input slopes agree, take absolute difference of intercepts; when slopes differ, keep active minus inactive. Every active slope-one cell is x minus a nonnegative deficit, the sum of inactive sibling values along its unique active-parent path. Let K be maximum deficit over active cells in the cone. For x≥K all affine formulas evaluate correctly, by induction (no active-minus-inactive expression becomes negative). This is a sufficient certificate, not a claim that K is the smallest possible onset. If the final apex slope is one and value ≥2, the actual dominant path on this chart has Z=0, since each slope-one vertex came from its unique active parent. Therefore rate≥1 on the union of all such certified slope-one charts, even for interior origins at depth 2^j−1 where every source has slope one. Finite-height failures outside the chart or zero-slope residual output remain open. The exact hole grammar explains why deleting the linear slope alone does not certify an integer cancellation.

## 5. Replays and fresh routes

125751 exact path-minimum DP sites through depth 500, all origin distributions verified. Exhaustive 16383 paths for depths 0..13 (105 possible origin/depth pairs), checking first exit, 2^m minimal paths, and injectivity of the two-word code.

- [Prior carry-free margin ideals](https://github.com/eliottcassidy2000/math/blob/ac67aecd4a692923d0c37281e1e457fff95f47e7/research/gilbreath-carry-free-margin-ideals.md) has the dual **increase**-both-thresholds question; here the sharp decreasing-arm law yields a physical hole-crossing time and entropy, not the same upper-ideal claim.
- [Session 501 Goldbach / polygonal / Zeckendorf representation hypergraph](https://github.com/eliottcassidy2000/math/blob/ac67aecd4a692923d0c37281e1e457fff95f47e7/07-reflections/goldbach-polygonal-zeckendorf-additive-bases-s501.md) separates smoothing from normal form; the forced active step and entire optional hole are precisely such a prefix-readable normal form, while the probability charge still needs independent raw parities.
- [October Sierpiński skew-Hadamard Thue–Morse tower, THM-4561](https://github.com/eliottcassidy2000/math/blob/ac67aecd4a692923d0c37281e1e457fff95f47e7/01-canon/theorems/THM-4561-the-sierpinski-skew-hadamard-tower-in-the-littlewood-problem.md) retains sparse dyadic corrections to Walsh rows; here a sparse wrong-step correction has a cost determined by its first shared binary scale, rather than by its isolated bit count.
- Abstract input [local-update/global-read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) explicitly separates carrier from actual winding. The remaining task is to charge long mask-zero excursions from numerical information, not to purchase still another parity detector. Actual prime adjacency remains a separate challenge.
