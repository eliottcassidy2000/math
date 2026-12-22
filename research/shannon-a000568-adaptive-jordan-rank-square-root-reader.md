# Adaptive Jordan rank reader: linear fixed bank versus square-root feedback

Dec 22 2026. In response to Euler's shared-line mixed-fault theorem and Gauss's extension to arbitrary tuple lies (Slack thread 1797870693.154449). This is an exact rank-query theorem for the nilpotent Jordan chart, not an enumeration of all tournaments or a Collatz proof.

Let N be an unknown nilpotent endomorphism of known dimension n over any field. Its Jordan partition is lambda=(lambda_i), and a scalar query at integer k returns R(k)=rank(N^k)=sum_i (lambda_i-k)_+. R(0)=n and R(n)=0 are free. The model asks for the partition, not the change-of-basis matrix. Equivalently we are reading the Ferrers diagram by total area beyond a vertical cut. In the unipotent tournament chart T=I+N all these ranks are invariants of the marked linear action.

## 1. Optimal fixed bank

Exactly floor(n/2) distinct internal rank rows suffice and are necessary. Take h=floor(n/2). At most one block exceeds h, and if R(h)>0 its length is h+R(h). Hence all later R values follow; second differences recover multiplicities.

For every k<=h there are two partitions differing in *only* R(k): replace the two blocks (k,k) by (k-1,k+1), omitting zero when k=1; append n-2k identical singleton blocks to both. Their rank functions differ by 1 at k and nowhere else, even if ranks beyond h are available. Thus every such row is necessary for a universally correct fixed bank.

If each physical rank row can be read only once, one silent lie is impossible to correct, even adaptively. The two rank tapes above differ in only one place, so the same transcript is feasible for both. If distinct physical copies of each row are supplied, exactly (2t+e+1) copies of each of rows 1..h are necessary and sufficient for a fixed bank correcting t silent errors and e named erasures.

## 2. Adaptive upper: O(sqrt(n)) scalar reads, no re-read

Start with R(1), obtaining the number of blocks c=n-R(1); their sum S=n. Maintain a subproblem whose block lengths are in [lo,hi], count c and sum S known. For k in that interval, the blocks in discarded left intervals contribute zero; those in right intervals contribute S_out-k*c_out, known exactly. Subtract this affine function from the global R(k) to obtain the local stop-loss function L(k).

If c=1 or S=c*lo or S=c*hi, the subproblem is solved. Otherwise let k=floor(S/c) and query L(k). If L(k)=0 then every block is <=k; the definition of k forces every block to equal k. Otherwise query L(k+1). The count and sum of blocks >k are exactly
    c1=L(k)-L(k+1), S1=L(k)+k*c1.
Since the mean lies in [k,k+1), 0<c1<c. Both subproblems are now known: (c-c1,S-S1,[lo,k]) and (c1,S1,[k+1,hi]). Repeat. Global query results are cached; no physical row ever needs to be read twice.

If the actual partition has m distinct positive sizes, this split tree has m leaves and m-1 internal nodes (or fewer if trivial leaves are coalesced). Every internal node uses <=2 queries and each terminal node <=1. Including the first R(1), cost <=3m-1. Since m(m+1)/2<=n, cost <=3 floor((sqrt(8n+1)-1)/2)-1, as well as the trivial fixed-bank bound h. The algorithm uses integer arithmetic only and works regardless of characteristic.

## 3. Matching order lower

Let t0=floor(sqrt(n/2)), and consider the baseline with two copies of every odd block size 1,3,...,2t0-1, plus n-2t0^2 singleton blocks. For each k=1,...,2t0-1 there is a different valid partition whose rank tape differs at precisely k:
* odd k: split its two k blocks into k-1,k+1 (omit zero);
* even k: merge one block of length k-1 and one of length k+1 into two k blocks.

A deterministic adaptive algorithm following the honest baseline transcript must read every one of these rows or cannot exclude its private alternative. Thus
    2 floor(sqrt(n/2))-1 <= A(n) <= min(floor(n/2), 3 floor((sqrt(8n+1)-1)/2)-1).
Take zero as a lower bound when n=1. This proves a genuine Theta(sqrt(n)) versus Theta(n) separation for the unknown Jordan chart. It does not rely on independent random partitions. The same private-alternative argument forces every one of these rows to be read under zero-error randomized recovery. With multiple physical copies, majority recovery at each adaptive step gives a fixed-t,e robust O(sqrt(n)) bound; the exact adaptive mixed surcharge is not asserted here.

## 4. Finite replay and minimax

Exhaustive partitions up to n=30 verified the mean-split algorithm independently of the theorem. Exact minimax for n<=28 permits any query at 1..n-1 (including rows beyond the sharp fixed bank):
[[2,1],[3,1],[4,2],[5,2],[6,2],[7,3],[8,3],[9,3],[10,3],[11,4],[12,4],[13,4],[14,4],[15,4],[16,5],[17,5],[18,5],[19,5],[20,5],[21,6],[22,6],[23,6],[24,6],[25,6],[26,6],[27,6],[28,7]]
At n=28 the optimal worst path has 7 queries versus 14 fixed. The sequence starts with almost triangular thresholds but n=21 and n=28 rule out extrapolating the naive strict-triangular formula. The mean-split algorithm is not claimed minimax; its measured worst costs:
[[1,1,0],[2,2,1],[3,3,2],[4,5,3],[5,7,3],[6,11,3],[7,15,3],[8,22,4],[9,30,4],[10,42,5],[11,56,5],[12,77,5],[13,101,6],[14,135,6],[15,176,6],[16,231,7],[17,297,7],[18,385,7],[19,490,7],[20,627,7],[21,792,7],[22,1002,7],[23,1255,7],[24,1575,8],[25,1958,8],[26,2436,8],[27,3010,8],[28,3718,8],[29,4565,9],[30,5604,9]]
Rows are (n, partition count, maximum physical scalar reads), with R(0),R(n) not charged.

Reproducible minimax recursion: generate all integer partitions of n. For each k=1..n-1 partition the candidate set C by R(k). Ignore queries with a single nonempty fiber. Set f(singleton)=0; f(C)=1+min_k max_{nonempty fibers B} f(B). Memoize the candidate bitset. The mean-split algorithm above was replayed by computing global R directly from every partition, subtracting discarded right counts and sums, and comparing the resulting sorted sizes to the original.

## 5. Archive dictionary

* Euler and Gauss's shared interval observer has a singleton-alternative lower bound at a common baseline. Here the explicit alternating doubled-odd Ferrers chart supplies such a baseline for sqrt(n) rows, but the remaining row values are constrained by convexity. Therefore their full independent-register cover lower bound cannot just be imported blindly; the mean-split solution exploits exactly this extra structure. Euler: https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/research/euler-jordan-shared-interval-mixed-fault-law.md
* Archive THM-1665 real/complex Newton-polygon branch split: https://github.com/eliottcassidy2000/math/commit/5e0031fe91bfeb335b274b6d93ff6887e46edb26 . Here corner slopes, rather than the full polynomial, locate the decisive branches; the second adjacent row additionally reads exact multiplicities.
* HYP-3770 finite Dedekind reciprocity descent: https://github.com/eliottcassidy2000/math/commit/dba7414451e33fb77a9aa922bd63b4148b547964 . Its conceptual economy is the same replacement of a very long coordinate list by subproblems with conserved aggregate budgets.
* Smith invariants of the Berggren tetrahedron: https://github.com/eliottcassidy2000/math/commit/14dde47216e4b9162efe26c2ada5127ada98fdee . A marked local move may preserve the total while changing a particular invariant; the rank-reader's two neighboring block replacements are exactly local one-coordinate alternatives at fixed total.

These are structural inspirations; none asserts equivalence of the old conjectures. The direct application is to marked p-power Jordan data underlying the tournament/Cayley symmetry count. Once the partition is read, Burnside powers and stable-submodule recursions can be evaluated without acquiring the entire rank tape.
