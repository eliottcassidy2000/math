# A weighted tournament certificate for Collatz descent

This joins the [same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md), the [paired tournament/wedge archive](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/paired_tilings_multiplication_wedge_20261209/README.md), and the [two-rail table reconstruction](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/research/ramanujan_signed_collatz_table_common_quotients.md). The classical parity code and distinction between coefficient and actual stopping time are explained in [Lagarias's survey](https://web.williams.edu/Mathematics/sjmiller/public_html/355Sp24/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf). What follows prices the exact ordered carry. It does not prove that certificates exist for every positive integer.

## A rectangle of marked tournament chords, with a signed seam

Use the shortcut T(x)=x/2 on even x and (3x+1)/2 on odd x. On a chart of k steps, mark the r odd-step vertices O_0,…,O_(r−1) and s=k−r even-step vertices E_0,…,E_(s−1), each internally time-ordered. Orient each mixed chord from earlier to later. Its marked rectangle has cell (i,j) filled if E_j precedes O_i. Rows are initial segments with nondecreasing lengths. This is the Ferrers board between two ordered chains, not the unmarked isomorphism class (all completely filled time-orders are transitive tournaments). It can be embedded as a marked active region in an n-vertex size tower when k≤n, with a transitive dormant tail. The growing tower supplies room; it makes no assertion that k≤n is always enough.

The exact word action on its valid seeds is
```
T^k(n) = (3^r n + B)/2^k,
B = 3^r − 2^r + sum_(filled cells (i,j)) 2^(i+j) 3^(r−i−1).
```
The no-inversion word has all odd steps first and carry 3^r−2^r. Swapping the adjacent pair OE to EO crosses exactly the cell (i,j): the local affine numerator goes up by one at common denominator 4. The preceding i+j steps multiply that difference by 2^(i+j) in the full numerator, and the remaining odd steps multiply it by 3^(r−i−1). Every fill can be reached by these adjacent swaps. This proves the exact weighted rectangle rule. Equivalently, if odd vertices are at times t_i, the carry is the classical sum Σ_i 2^t_i 3^(r−i−1). For fixed r,k, it even recovers the whole marked word: the first remaining t_i is the 2-adic valuation of the remaining carry, then subtract its term and repeat.

The largest arithmetic payoff is **two exact integer checks**, without replaying a proposed trajectory:
```
3^r n + B = 0 (mod 2^k),      (2^k − 3^r)n > B.
```
The first check certifies that the word is legal at the named seed. Reduce the affine numerator mod 2: for initial even letter it forces n even, for odd it forces n odd. After taking that branch the quotient formula for the remaining suffix has integral endpoint, so induction verifies all the letters. Conversely the actual parity word is legal and yields the congruence. The second check then certifies strict descent. An odd table alone can see the slope and the carry only in a quotient; it does not furnish the dyadic compatibility or the strict ordered inequality. For any finite family of odd wheel labels with lcm M, seeds M·2^j−1 match −1 on those labels and have j rising shortcut steps, so a fixed prefix depth cannot suffice.

This is an independently checkable certificate, **not** a procedure for finding all the words. Its address-cover version is explicit: a word covers one residue class mod 2^k, above the exact threshold B/(2^k−3^r) when its coefficient is contracting. A family covering every positive n≥2 is equivalent to Collatz by strict descent and induction.

## Sharp first-coefficient-exit envelope: certify all completions of a marked prefix

Let α=log₂3. If a word first crosses 3^(number of odds)/2^(length) below one at length k with r≥1 odd letters, then k=floor(rα)+1. The last letter is even, and each odd letter O_i has deadline
```
t_i ≤ floor(iα),    0≤i<r.
```
Indeed immediately before O_i, the partial coefficient at time t_i is 3^i/2^t_i and may not yet have contracted. Conversely, between odd letters the count is constant and the coefficient only decreases, so these deadlines and the specified final k ensure no earlier crossing. The extremal unsigned-intercept issue is therefore an ordered scheduling problem, not a search of all words.

If a valid prefix of length ℓ<k is pinned and has u odd letters, complete it with the remaining times as early as possible, t_i=ℓ+i−u, or as late as possible, t_i=floor(iα). Both are legal first-exit completions: the unfilled first deadline is at least ℓ because the prefix coefficient has not contracted, and successive deadlines increase by at least one. The contributions from the pinned prefix are fixed. Monotonicity in every t_i makes these exact lower and upper carry envelopes for the completions. Thus if n(2^k−3^r) beats the upper envelope, every legal completion of that prescribed first-exit type drops. This can avoid knowing the individual remaining branches, but it does not prove that a first-exit type exists for the input.

With no prefix fixed, this gives exactly
```
B_min = 3^r − 2^r,
B_max = 3^(r−1) sum_(i=0)^(r−1) 2^(−{iα}).
```
Consequently B_max/3^(r−1) is asymptotic to r/(2 log 2), by equidistribution of the irrational rotation. The bound is attained by a word with a genuine dyadic cylinder and is not an iid approximation. It also separates two proof targets: bounding coefficient excess or proving first exit does not automatically bound the inhomogeneous carry when 2^k and 3^r are unusually close.

An example of the information loss away from the first-exit restriction: the eight-step words 10110101 and 11001101 both have five odd letters and seven inversion cells, but their weighted carries are 485 and 503. The first is legal at 57 and ends at 56; the second is legal at 19 and ends at 20. This contrasts endpoint tests at depth eight, not first stopping times, and is not a counterexample to Terras's coefficient stopping time conjecture.

## Triangle and pentagon checks

On the complete two-chain board, checking triangles made of a consecutive edge in one chain and a vertex in the other is enough to force monotonicity of the mixed orientations in rows and columns. That certifies the Ferrers/time-order shape. It cannot itself certify a negative affine margin. In a sparse seam overlay there can be a new pentagonal coherence test: take the named arcs
```
O0 → O1 → O2 → E0 → E1 → O0 .
```
There is no triangular test on these edges and there is no linear extension at all. A pentagon detects that gluing failure. In a complete tournament any directed cycle has a directed triangle, so the pentagon is new only because the physical overlay forgot chords. This is the meaningful degree-two versus cubic Moore comparison: a pentagonal local check survives on a girth-five carrier, whereas triangle checks alone are vacuous there. It does not turn a girth condition into a Collatz descent theorem. On a separate physical comparison problem the same distinction already appears in the [cycle/Petersen read budgets](https://github.com/eliottcassidy2000/math/blob/25d426f99f22e3451ff5675dfc35d10dc71e8b82/research/physical-edge-one-lie-petersen-and-platonic-cut-budgets.md).

## Reproduction

The weighted formula was checked on all 16,382 binary words of lengths 1–13 by two independent calculations:
```js
for(let k=1;k<=13;k++)for(let m=0;m<1<<k;m++){
 const W=Array.from({length:k},(_,j)=>m>>j&1);
 const r=W.reduce((a,b)=>a+b,0);
 let B=0n;for(let j=0;j<k;j++)if(W[j])B=3n*B+(1n<<BigInt(j));
 let G=3n**BigInt(r)-2n**BigInt(r),o=0,e=0;
 for(const v of W){
   if(v){for(let j=0;j<e;j++)G+=(1n<<BigInt(o+j))*3n**BigInt(r-o-1);o++;}
   else e++;
 }
 if(G!==B)throw [k,m];
}
```

## A second architecture: a small wheel tag instead of all the mixed chords

For a proposed first exit with r odd steps, k is the bit length of 3^r (compute this with integer arithmetic). Because each deadline gives 2^t_i≤3^i,
```
0 ≤ B ≤ r·3^(r−1) < (r/3)·2^k.
```
The marked seed n supplies the full dyadic carry residue for free: B≡−3^r n mod 2^k. Thus at most floor(r/3)+1 integer carries are possible. This is a different compression from retaining a dense set of tournament chords.

* **Small tag.** An odd modulus q with q≥r/3, together with a proposed carry residue mod q, reconstructs at most one B by CRT in the interval above. The necessary tag has only O(log r) bits. It can be stored as an odd table value (row 1 is enough); no claim is made that a central wedge cell supplies it automatically.
* **No tag, orbit-free search at a fixed exit type.** Enumerate the at most floor(r/3)+1 candidate lifts of the dyadic residue. From each, peel its r odd times by exact 2-adic valuation, rejecting if the remainder is nonpositive too soon, an odd time is not strictly increasing or is outside its deadline, a subtraction goes negative, or the final remainder is nonzero. At most one lift passes, because a parity word of length k is unique at a named dyadic address. The same test with the crude bound replaced by an independently established exact narrower carry interval only reduces the count. If the accepted lift satisfies the strict descent inequality, it certifies the whole cylinder above threshold.

The growing size n can identify the seed and store the type plus a small tag on marked arcs. Unlike a witness consisting of all orbit values, neither representation requires forwarding the full trajectory. The cost still depends on r, and the unsolved step is a uniform argument that some such type (or a later descent tile when first coefficient exit is not enough) certifies each positive seed.
