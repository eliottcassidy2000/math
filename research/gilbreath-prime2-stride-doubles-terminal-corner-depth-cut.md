# The physical stride doubles the late prime-2 corner cutoff

The [flat joint mask](https://github.com/eliottcassidy2000/math/blob/d1a5f9c58a054ce21517a577a596021492482398/research/gilbreath-prime2-flat-joint-pascal-mask-and-rank-veto.md) exposes a depth saving in the [earlier terminal corner cut](https://github.com/eliottcassidy2000/math/blob/2751085811834ad3d46eb107cf9738a0c8a1f2b2/research/gilbreath-prime2-pascal-turn-cancellation-deep-terminal-collar.md). The actual pure ribbon advances by **2P**, not P. A high difference removes 2P units of the physical Pascal degree, while it costs just one row rank.

Using the same published half-gap cap and actual width-8192 anchor, a prospective first failure needs at least **1,968 free odd turns** and **984 free alternating clusters** strictly after age **33,554,431**, all in its terminal collar. There is at least one free odd turn strictly after **98,025,471** (larger projection cost, smaller rank requirement). These are necessary conditions, not an exclusion on actual primes.

## Exact projection degree

Write Q=2P. Along the physical pure selector x=Qq+v, one high difference changes the degree of A_D(x+c) to D−Q because (1+z)^Q−1=z^Q in characteristic two. The same holds for ordinary binomial atoms, and for reflected atoms up to a fixed shift (apply reciprocity for A_D, or reflect the ordinary binomial). Thus K high differences annihilate every moving-path term of degree strictly below QK, instead of merely those below PK. The projected rank is still at least P−K. This removes all path marks through age T=QK−1 and permits the same local charge accounting strictly after T. The selected terminal bank is either pure or the XOR of two adjacent physical rows; both have stride 2P, as verified below.

## Why the selected physical stride-two bank is full rank

The [two-selector proof](https://github.com/eliottcassidy2000/math/blob/921e074993d7806e27ef64d5d336aabd8eb06001/research/gilbreath-pascal-two-views-strip-all-ragged-defects.md) actually permits a stride-two physical bank itself, not merely the full stride-P bank. Here is the precise choice. Put H=floor(s/P); along any column the corrected collar is a polynomial of high index q of degree ≤H. If H=2m+1 choose the pure even rows q=2t, t=0,…,m; Lucas leaves only even high degrees and a polynomial in t of degree ≤m. If H=2m choose the XOR of q=2t and 2t+1, t=0,…,m−1; Lucas leaves only odd high degrees, so the degree in t is ≤m−1. These are all physical complete blocks, never the corrected endpoint. In either case a column combination vanishing throughout the selected physical bank vanishes as a polynomial of t. It then vanishes on the corresponding pure or XOR raw anchor bank, at its aligned (possibly negative) high coordinates; those were independently tested full rank in every alignment. The selected physical bank is therefore full rank.

In the XOR case the selected operator is an initial Δ^P followed by stride 2P. That initial difference only drops the degree further; the stated conservative cutoff survives unchanged. In the exact joint mask one simply subtracts P from E0 in that case. The phase-zero raw bank used to lower-bound s itself can always be the pure one; its purpose and domain differ from those of the selected terminal bank.

## Make sure the cut is inside the terminal collar

Let d be the first nonbinary wall depth, and s<d its last previous 1, in the half-gap convention. Before d the wall is binary, so ordinary left Pascal inversion represents the actual top parity prefix b_i (i<d) by a binomial polynomial of degree s:
```
b_i = Σ_(j≤s) w_j binom(i,j) mod 2.
```
The unshifted phase-zero pure ribbon from the [width-8192 certificate](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-two-selector-8192-physical-collar-mass.md) is entirely before d once d reaches its published anchor 134,482,470. On the stride-Q rows each binomial term above factors by Lucas into a low vector and a high polynomial of degree at most floor(s/Q). Therefore full rank P on that raw prefix forces s≥Q(P−1) = **134,201,344**. This argument uses only the phase-zero raw ribbon to place the cut; the actual turn tariff still uses the aligned physical ribbon inside the terminal collar. It avoids assuming the collar is long enough just from a larger depth calculation.

## Numbers

For P=8192 and K=2048: T=33,554,431 and the late rank is at least 6144. The terminal loss is at most 735 because the half-gap cap is 738 and the terminal branch arrives at h+1≥3. The existing half-rank turn cancellation therefore forces
```
ceil(6144/2)−2−735−floor(735/2)=1968
```
free odd turns. The common ternary remainder and endpoint-count calculation gives at least ceil((6144−3·735−4−2)/4)=984 distinct free clusters. After the [dyadic mergers](https://github.com/eliottcassidy2000/math/blob/d784bc7a2fd4a0a6f7964d08508cb0affc874410/research/gilbreath-prime2-dyadic-straight-gaps-merge-turn-packet-endpoints.md) the stronger mixed inequality C+B≥1967 holds at this doubled depth as well. By the flat mask computation the corresponding endpoint matrix itself needs at least 3933 rank after the two boundary columns are removed.

For K=5983 the projected rank is ≥2209, T=98,025,471, and the turn tariff still forces one. Both times lie below the necessary minimum s just proved. The [published consecutive-gap census](https://www.ams.org/mcom/2014-83-288/S0025-5718-2013-02787-1/S0025-5718-2013-02787-1.pdf) supplies the cap for the declared finite range; these deductions are not a claim of a uniform global gap cap.

The relevant archive operations are the [dyadic Pascal shell localization](https://github.com/eliottcassidy2000/math/blob/d0dcee201eea24e42e2f4b9e37a5247174c9e865/research/gilbreath-prime2-shiu-forces-named-dyadic-shells.md), the [same-address Collatz height budget](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf), and the [four-zero diagonal rank chart](https://github.com/eliottcassidy2000/math/blob/main/research/four-zero-diagonal-rank-and-gilbreath-first-arrival.md). The exact physical stride, not merely the number of nominal columns, is the lever. Actual exclusion still requires an arithmetic bound on the surviving very deep free-corner geometry.
