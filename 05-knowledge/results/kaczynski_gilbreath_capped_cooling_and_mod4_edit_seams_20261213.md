# The height price of a cooling deck and the first integral edit bit

Two complementary extensions in the same Gilbreath chart: [Hadamard's post-merge cooling intervals](https://github.com/eliottcassidy2000/math/commit/9455c4b1dd5cf3088827af9ae12b6cfc5c8f59fc) can be bounded by **driver height as well as hot-tick count**, and the [Shannon–Euler endpoint parity ledger](https://github.com/eliottcassidy2000/abstract-structures/commit/3f4cea2cdfcb241f8e7bb502d85d07b7db3ad2b8) has an explicit next integral bit. These computations retain the numerical information that does not survive XOR. Neither asserts that consecutive primes always give a cold apex.

## 1. Height-sensitive backward cooling

A driver c acts by F_c(x)=|x−c|. On a prescribed parity, write the set of successful entrances (landing in {0,1} by the prescribed final time, with any intervening reheating allowed) as maximal parity intervals. Such intervals have spacing 2 internally; successive starts are at least 4 apart. In a backward step, every interval gives its positive translated branch c+I, and those values y≤c also give the reflected branch c−y. Only intervals meeting [0,c] can branch, and an interval starting at 0 or 1 cannot increase the number of components: its two images overlap or touch at distance 2 in the output parity grid. Other reflected pieces may merge but cannot create more than one extra component each. Therefore if the current count is k, the increase is bounded by
```
min(k, floor((c+2)/4)).
```
Indeed possible branching starts lie between 2 and c and are four apart. Low words c∈{0,1} never increase the count, and the first backward hot tick produces at most one interval: the successful terminal parity interval has a bottom index, and every preceding low-run pullback of it still has a bottom index.

In particular, for h≥1 hot ticks (c≥2), each of height at most B, the successful set has at most
```
min(2^(h−1), 1+(h−1) floor((B+2)/4))
```
components. The sum of the individual height bounds is an alternative to the uniform B. This improves the exponential count on height-capped drivers, including any actual prime driver word with a specified cap on its input gaps.


For a known forward shelf [L,U], intersect at the end. [Gauss's separate width bound](https://github.com/eliottcassidy2000/math/commit/a22ce4171bb9299142e6a38964a244d1729b85d2) further gives 1+floor((U−L)/4). The driver bound controls the global backward list *before* a narrow shelf is available; the forward width can only improve it.

**Sharp threshold for the full exponential.** For h≥2 the least largest hot driver that permits all 2^(h−1) components, even allowing arbitrary low runs between hot ticks, is exactly **2^h−2**. Necessity: every hot tick after the first must fully double, so at the last backward hot tick all 2^(h−2) current components must branch. Their starts must lie in [2,c] and be four apart, forcing c≥4·2^(h−2)−2. Sufficiency on the even lane: use backward drivers 2,4,…,2^(h−1), followed by 2^h−2. After the first h−1 hot ticks the exact set is {2,6,…,2^h−2}, by induction using the two translated/reflected branches. The last reflection gives exactly {0,4,…,2^(h+1)−4}. These are 2^(h−1) isolated points on the even shelf. The h=1 convention is simply one interval and least hot driver 2. Thus the exponential count is genuinely dyadic in its minimum required height, despite a larger ternary witness also attaining the count.

**Sparse two-ended implementation.** Keep sorted disjoint maximal parity intervals in a deque with a global lazy translation. For each backward driver, translate the entire current deck by +c lazily. Before translation scan only the prefix whose intervals meet [0,c]; reflect their intersections with [0,c] and reverse their order. The reflected list is wholly to the left of the translated list (≤c versus ≥c); merge touching intervals at their join. This uses O(1+c) operations per tick, independent of the total number of far-right intervals. Grouped low runs may instead use Hadamard's exact debt shift. Thus far-out successful heights need no per-step processing; they are retained, not treated as if their inverse branches had vanished. This controls representation complexity, not whether the actual merged prime height belongs to the successful set.

## 2. The next bit after the mixed Pascal parity read

Let the retained vertices of a marked interval carry integer heights u_v (for odd prime labels use u_v=(p_v−1)/2). For a subset S of named optional insertions, let A(S) be the absolute apex and P(S) the signed forward-difference apex on that word. The depth n_S is its length minus one. At depth t put U^t=D^t u, and define
```
e_(t,j)=1  if U^t_j>U^t_(j+1) and the two inputs have opposite parity;
         0 otherwise.
X(S)= XOR over (t,j) with 0≤t<n_S and binom(n_S−1−t,j) odd of e_(t,j).
```
Then **A(S)≡P(S)+2X(S) mod 4**. The exact integer identity at one seam is |r−l|=(r−l)+2(l−r)_+. Iterate it by D U^t=Δ U^t+2 (U^t_j−U^t_(j+1))_+, retaining the actual integral intermediate rows inside each local correction. Modulo four, the correction enters only at the indicated Lucas positions and only with a strict falling comparison and mixed parity. No orientation bit is needed at equal parity. For the mixed edit coefficient, Möbius signs on 2X reduce to XOR. Thus the first bit missing from the parity deck is a specific orientation read, not every sign in every triangle.

The signed part P has a direct non-exponential deck evaluation. For any order k of the Boolean mixed edit, let d be the depth with none of these k edits present (keep any other fixed edits fixed). A retained vertex has index i in that base word and a coefficient
```
[z^i] (z−1)^d · (−z^(−1))^L · (z−2)^R
```
in the mixed signed apex, where L and R are the numbers of the named edits to its left and right. For a queried optional vertex, condition on its presence, let d+1 and i be the depth and its index in that one-insertion word, and count L,R among the other named edits; the identical formula with d+1 gives its coefficient. To prove this, a chosen left insertion multiplies the coefficient kernel by (z−1)/z, and a chosen right insertion by z−1. Alternating over subsets subtracts one from the corresponding factors. Modulo four the right factor is just z^R−2R z^(R−1); thus at most **two shifted signed Pascal reads per vertex** recover the whole signed part. More generally modulo 2^a retain only the first a binomial terms from (z−2)^R. Modulo two this is exactly Euler's shift by left count minus right count.

### The two-repair witness is pure orientation at this bit

For Shannon's retained prime word (3,5,7,11,17,19,31,47,71,73) with optional 37,59, the rows (neither, 37, 59, both) have
```
absolute apex A         2     1     1     2
signed apex P mod 4     0     3     1     0
Lucas orientation X     1     1     0     1.
```
The mixed signed apex is zero modulo four, while the mixed orientation read is one. Hence the observed mixed height +2 lives entirely in the first orientation bit; it is absent both from the original Pascal parity deck and from its signed linear lift. This isolates the residue-level image of [Hadamard's integral two-edit fold charge](https://github.com/eliottcassidy2000/math/commit/c737877d1424e004940d9a08404ce266f7581402). The witness is a subsequence of primes, not a counterexample on consecutive primes. A true-prime proof must control these oriented contributions or the higher height itself, not assume the old parity deck gains sensitivity by increasing the number of edits.


### Chronology version of the same missing bit

[Shannon's unit-versus-hot swap](https://github.com/eliottcassidy2000/math/commit/e320b79e4bb49b6ab97c0fbc85934ae5eb0229e7) gives either zero immediate effect, or a same-parity pair of outputs two apart. In the latter case carry only the pair midpoint m and its order. On a common subsequent driver d, the pair collapses precisely if d=m. Otherwise the new midpoint is |m−d| and the sign of the difference reverses precisely if d>m. Thus a single dangerous swap's final effect is exactly zero at the first midpoint hit, or ±2 with the sign given by the parity of the strict reverse crossings. For a sequence of such swaps, telescope along the **actual intermediate words**. Their net change modulo four is twice the parity of the swaps that survive to the deadline. This is another direct orientation read; it does not assert that chronological changes are legal movements of actual prime gaps.

## Archive transfers

- [Gaussian content charges in the Berggren synthesis](https://github.com/eliottcassidy2000/math/commit/24b7a16d0af2343ccbbfc324db220f9b5e834cdd): content and orientation are separate in a marked lift; the sign correction above has its own bit even after the signed linear transport is known.
- [Exact Artin fibre escape](https://github.com/eliottcassidy2000/math/commit/49f5e2bd949379796de11b2bab8517cd8467c4c8): separate states still capable of branching from an escaping part whose dynamics no longer feeds that branch mechanism. Here heights above a bounded hot driver move only by translation on the backward deck.
- [Signed Hoffman–Singleton triangle transport](https://github.com/eliottcassidy2000/math/commit/2ac54f0e5fc71864094bdc354141b92c407dc5dc): a comparison that is exact after losing signs may still hide a finite integral register. The hidden register here is explicit modulo four, rather than the same object as the ternary orthogonal defect.
