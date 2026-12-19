# Attaining the pitch-error floor with a smaller admissible span

For L entries, lag r<L, and a pitch whose least missing prime is q, the [lane-by-lane wheel bound](https://github.com/eliottcassidy2000/math/blob/cb74108c89847790d1c9ae57dff7e8f67487bd6b/research/heraclitus-prime-pitch-lane-sharp-error-floor.md) is E*=sum_j (ceil(l_j/(q−1))−1) for positive prime windows above q. Here l_j is the length of lane j. Its existing admissible construction used a primorial through L. We only need a primorial through twice the number of cells in a full run block.

**Theorem.** Put H=q−1 and K=rH≤L. An admissible L-tuple with a common pitch D of least missing prime q attains the exact error floor at a span Δ satisfying
```
log Δ ≤ log L + O(K) + K log(max(1, log L / log(2K))).
```
The implied constant is absolute. In particular, if K=O(log L/log log L) the span is polynomial. At fixed lag this gives polynomial span up to q of order log L/log log L; at q proportional to log L the bound is quasipolynomial, and does not settle whether polynomial span is possible there. Admissibility is unconditional. Finding a translating start realizing consecutive primes still requires Dickson or a new result. The span here is the length of the tuple, not an upper bound on such a start.

## Small primorial, then greedy omitted residues

Set Y=2K, W=product of primes at most Y, and P=product of primes less than q. Choose
```
D=(r+1)W+P;
block offsets b_(t,j)=tD+jW  (0≤t<H, 0≤j<r).
```
Since Y≥q, D is divisible by P and not q. The block is increasing in row-major order because D>(r−1)W. Take T to be the least positive multiple of W strictly larger than HD+(r−1)W, so T=O(KW). Put candidate full blocks at offsets 0,T,…,(M−1)T and eventually keep B=ceil(L/K) blocks. Within each kept block the lag-r differences are D. Across a boundary they equal a positive integer times T minus (H−1)D, hence exceed D. Truncate the concatenated sorted list after L entries. Every lane is split at each H entries, producing exactly E*.

Admissibility at small primes needs no choice. At p≤Y, shifts T and W vanish; if p<q, D does too, and if p≥q the H row residues occupy fewer than p classes. At p> L admissibility follows from cardinality. For each remaining prime Y<p≤L, a candidate block occupies at most K distinct residues. Averaged over the p choices of an omitted residue, at least a fraction 1−K/p of the current blocks avoid it. Choose a residue maximizing survival and discard all blocks touching it. Previous omissions survive deletions. Starting with
```
M = ceil(B / ρ),    ρ = product_(Y<p≤L) (1−K/p),
```
leaves at least B blocks. This argument even works if some such p divides T; it needs no distribution or independence of candidate shifts.

## Span estimate

Every p in the product exceeds 2K. Expanding −log(1−K/p) gives K sum_(Y<p≤L) 1/p plus O(K² sum_(p>Y) p^(−2))=O(K) for the error term. The [prime reciprocal estimate](https://ems.press/content/serial-article-files/50007#page=1) gives the logarithm of the ratio of logs, up to O(1) when the sum is nonempty. The standard Chebyshev bound log W=O(Y) and B≤2L/K give Δ≤MT=O(LW/ρ). This proves the estimate without modeling primes as independent.

Exact small replays of the greedy stage:
```
L  r  q     D          span         breaks
15 3  5  892371486   4684950270       3
40 2  5      90096      7447458       8
60 2  7  669278640  70497347070       8
60 1 11   19399590   3229998660       5
11 1  2          5           84      10
```
For these checks choose the smallest residue in a tie, start with ceil(B/ρ)+1 candidates, and verify all residues, each individual lag identity, and the computed lane floor. A larger upper bound than the one in a specific older example is not a claim of pointwise numerical optimization. The improvement is the asymptotic span in the stated regime. There is no assumed initial prime-2 prefix.
