# Uncapped Cramér–Gilbreath: exact rate one for every sublinear dominant-ancestor boundary strip, without any background cap
2026-12-22. Extends [Weil's uncapped isolated endpoint theorem](https://github.com/eliottcassidy2000/math/blob/f9ac5320960414da4693159e5a2a99d18ce6adb3/research/weil-gilbreath-uncapped-cramer-endpoint-spike-exponent.md) beyond a cap or a typical-background conditioning. Model: independent geometric X_i on nonnegative integers with ratios v_i=log(i)/(2+log(i)), from [Chase–Hunter–Tao's Cramér model](https://arxiv.org/html/2607.08712v1). A_n is the apex after n-1 absolute-difference rows; failure F_n means A_n>=2. This is not an estimate for actual consecutive primes.

## Theorem
On F_n there is an intrinsically named **dominant raw ancestor** I_n: from the apex always follow the larger parent, recursively. For any integers 1<=L_n=o(n), even arbitrarily slowly sublinear, define
```
E_n={F_n and min(I_n,n+1-I_n)<=L_n}.
```
Then
```
lim -(log n)/n log Pr(E_n) = 1.
```
There is NO restriction on any other raw values, so arbitrarily many large spikes are allowed on this event. A counterexample to the global proposed exponent 1 could only have a genuinely macroscopic-interior dominant ancestor, not a near-endpoint one.

Quantitatively, for fixed 0<alpha<1/2, let H(x)=-x log x-(1-x)log(1-x) (natural logs) and u_alpha∈(0,1/2) solve
```
log 2-H(u_alpha)=H(alpha).
```
Then liminf of the rate for a failure whose dominant ancestor is within the outer alpha*n sites of either side is at least 2u_alpha. Examples (alpha, rate lower bound), numerical only: .001,.8744103; .01,.6684941; .025,.5261336; .05,.3917520; .1,.2411451. The universal .2938153 lower bound from Weil may of course be combined. No claim of sharpness at fixed positive alpha.

## 1. Exact deterministic signed height receipt along the actual ancestor
For any nonzero apex a, the larger parent is unique and is at least a. Thus recursively every selected ancestor is positive, so the dominant path is unique and has n-1 steps. At each step the larger parent is exactly its child plus the smaller parent. Reverse direction: start at the raw ancestor at i and expand the chosen interval one endpoint at a time, until reaching the full interval. Denote the sibling apex (on the adjacent interval of the same size as the old chosen interval) at each step r by b_r. Along the ACTUAL dominant path,
```
X_i = A_n + sum_(r=1)^(n-1) b_r >= 2 + sum_(r=1)^(n-1) (b_r mod 2).
```
This is a physical height ledger, not a bound on the maximum of the parity array and not an arbitrary chosen high path. It applies however many other spikes lie in the tape.

## 2. Each fixed candidate path has a full fresh-bit Pascal register
For a *fixed* expansion path from i, independent of whether dominance holds, name the origin parity and all sibling parities. At the step from an interval of size r to size r+1, the sibling cone contains the newly exposed endpoint and exactly r-1 already revealed coordinates. Modulo 2, absolute difference is addition, and the apex of that cone has Pascal coefficients including coefficient one at the newly exposed end. Hence each sibling parity is the new raw parity XOR an already known bit. The entire map from raw parity vector to (origin parity, sibling parities in chronological order) is triangular and bijective. In the fair model this makes the complete register iid for each FIXED path, but never says the register of the randomly chosen dominant path is independent.

For geometric X_j, the odd probability is
```
q_j = v_j/(1+v_j) = 1/2-1/[2(1+log j)].
```
Thus for any fixed path, conditional on previously exposed raw parities, the next sibling bit has probability in [q_j,1-q_j]. The deviations sum to O(n/log n), uniformly over exposure orders. More precisely for fixed t>0,
```
E exp(-t sum B_r) <= product_(j != i) (1-q_j+q_j exp(-t))
                   = [(1+exp(-t))/2]^(n-1) exp(O_t(n/log n)).
```
Chernoff optimization gives P(sum B_r<=u n) <= exp[-n(log2-H(u))+o(n)] for each fixed u<1/2, uniformly over paths. The Hoeffding martingale argument also gives P(sum B_r< n/2-δ n) <= exp(-c δ² n) when δ≫1/log n; this bound is uniform even with δ→0. These are estimates for fixed candidate paths, so a union bound will explicitly pay the cost of selecting the real one.

In fact the fixed-path exponent is sharp even with X_1's deterministic parity. Conditional on the origin parity, the triangular bijection turns all other independent raw parity coordinates into a uniform binary reference, with density on the allowed subspace between exp(-O(n/log n)) and exp(O(n/log n)); omit the fixed bit j=1. If j=1 was not the origin it imposes one nontrivial affine binary equation on the sibling register. Intersecting an all-bit Hamming ball of radius un with this affine hyperplane still has at least half the number of vectors of radius un-1: choose a nonzero coordinate of its defining functional and flip it if necessary, a map of multiplicity at most two. Thus P(sum B_r<=un)=exp[-n(log2-H(u))+o(n)] for 0<u<1/2, uniformly over paths, with no inference of dominance.

## 3. Pay only the path entropy of its raw origin
Paths expanding from i have exactly i-1 left steps and n-i right steps, so there are binomial(n-1,i-1) of them. The set of paths whose raw origin lies in a sublinear margin has exp(o(n)) members. More explicitly its log cardinality is <=log(2n)+(n-1)H(L_n/(n-1)) for large n. Choose δ_n→0 with δ_n²≫H(L_n/n)+1/log n. A union bound over those paths gives
```
Pr(any such fixed path has parity charge <n/2-δ_n n)
 <= exp[-omega(n/log n)].
```
On its complement, deterministic telescoping on F_n forces the true dominant raw input X_I>=n/2-δ_n n+2. Therefore
```
Pr(E_n) <= 2L_n v_n^(n/2-δ_n n+O(1)) + exp[-omega(n/log n)].
```
Since -log v_n ~2/log n, the liminf rate is at least 1. Weil's typical-background endpoint spike subevent has rate exactly 1 and its rightmost endpoint is the dominant ancestor (the whole path of sibling subtractions stays strictly above each sibling). It is a subset of E_n and gives the matching limsup. This quantifies the entire near-boundary failure class rather than only a particular isolated spike witness.

For fixed alpha, the same path union costs exp(n H(alpha)+o(n)). Any u<u_alpha gives strictly more Chernoff exponent log 2-H(u), so the low-parity path event is exponentially small on scale n. The remaining event forces a raw geometric spike at least u n, giving the lower bound 2u; let u increase to u_alpha. The position restriction is essential: the midline has path entropy approaching log 2, so this argument does not itself force an interior charge proportional to n.

## 4. Replays and historical splices
Exact integer replay: for n=1..9, enumerate every left/right expansion word and every parity tape, compute literal Pascal rows by XOR and verify the triangular register runs once through all n-bit values per path. 511 paths, 174,762 path/tape tests. For n=1..8 all raw tapes on 0,1,2,3 with positive apex: compute literal absolute-difference rows, walk the actual larger parent, and check the raw ancestor equals apex+sum of actual sibling heights. 46,199 positive-apex receipts pass. These are finite sanity checks of the deterministic lemmas and do not replace the all-n proof.

* [March intra-class wiggly tournament base-path profiles](https://github.com/eliottcassidy2000/math/commit/34d43035baeadfcf74d49e40bd5ea01085ee0697): changing a named base path changes the observed local tape despite the abstract tournament remaining fixed. Here a randomly selected dominant path is not interchangeable with a fixed parity register; its number must be explicitly charged.
* [July THM-1390 regular-versus-distinct path-homology audit](https://github.com/eliottcassidy2000/math/commit/ea35ba803c9550691a317178061cbc0a9244c115): the carrier's actual path convention determines a count and cannot be replaced by a broader class. The dominant ancestor really expands a contiguous interval, so its raw start fixes exactly the number of left steps.
* [March weighted domino cluster/Delannoy transfer](https://github.com/eliottcassidy2000/math/commit/c52c7c683a463023cea6da7030ed5f320d71c9c7): one pays each actual monotone path block before aggregating; here one fresh endpoint is read per expansion and the combinatorial entropy is exactly binomial, not an independent shadow.

This localizes what any competing uncapped mechanism must do. The main remaining probabilistic target is charge on the actual macroscopic interior dominant path (where sibling parities and dominance interact); actual prime adjacency additionally needs genuine conditional innovation.
