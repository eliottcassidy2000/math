# Prime cap witnesses via exact earliest/latest wheel paths

Extend [our shared variable-cap cover](https://github.com/eliottcassidy2000/math/blob/de69cae4eed7dd0e59477987c21199fde8a5a3ad/research/gilbreath-aligned-variable-height-cap-prime-witness-cover-million.md), [Euler's boundary crossing/accounting](https://github.com/eliottcassidy2000/math/blob/0e48411935c272ad3d320c1fc3fb54ec590f0a51/research/euler-gilbreath-cap-cover-exact-boundary-crossing-cost.md), [Lagrange's indexed parity credit](https://github.com/eliottcassidy2000/math/blob/fd2071741c7c406141f4c4f35286e979a8360f56/research/lagrange-gilbreath-indexed-parity-credit-cap-witness-cover.md) and [Hadamard's direct-seam smaller heads](https://github.com/eliottcassidy2000/math/blob/f6b1f79e8297bfb4a7f8b2c005542597fb1d9df7/research/hadamard-gilbreath-direct-seam-variable-cap-pareto-2060.md).

Here the goal is to certify the finite caps using fewer *individually checked prime witnesses*, conditional on the indexed raw parity tape. We exploit arithmetic restrictions on all possible locations of omitted primes, not only the sum of their gaps. Sieve work and parity/index information are separate inputs.

## 1. Exact interval extremizers from the same ending word

Given named prime anchors p_i,p_j with their true indices i<j, the supplied parity of each intervening half-gap determines every intermediate prime ending 1 or 3 mod4 (starting at p_i mod4). Consider completions by any increasing sequence of odd candidate integers with these endings, not divisible by any odd prime ≤P. All anchors here exceed P. Every genuine prime completion satisfies those conditions, but not every such wheel completion is an actual consecutive-prime sequence.

Construct E_i=p_i and greedily choose E_(k+1) as the least larger wheel candidate with the required next ending, for i<=k<j−1. From the right construct L_j=p_j and greedily choose L_k as the greatest smaller wheel candidate with its required ending. In any admissible completion Q, coordinatewise
  E_k <= Q_k <= L_k
because each of the two nearest-candidate maps is monotone. The actual prime tuple is feasible, so no inversions between these extremal chains occur.

**Exact largest possible half-gap at each cut k:**
  (L_(k+1)−E_k)/2.
The upper bound is immediate from the coordinatewise bounds. For attainment splice the earliest prefix through E_k to the latest suffix beginning at L_(k+1). The gap is positive since the actual prime pair lies between these two extrema, and both pieces share the same fixed ending word and anchors. This gives a valid wheel completion attaining the bound. In particular an interval certifies cap B in the wheel model iff *every* such gap is ≤B. This is linear-size forward/backward transport, no simultaneous search over hidden prime residues.

For P=1 the candidate set is all odd integers. The exact bound simplifies to the Lagrange credit
  max gap = S−Σ m_k+max m_k,
where S=(p_j−p_i)/2 and m_k=1 if the half-gap parity is odd, 2 otherwise. For P>=3 the same formula with just independent gap minima would lose information; the two endpoint paths retain the intrinsic wheel phases.

## 2. Global finite witness optimum within this model

An interval valid for cap B stays valid under restriction to a subinterval with actual named prime endpoints: any admissible subinterval completion can be glued to the actual prime tuple outside it, yielding a full wheel completion. As a result, the farthest valid right endpoint R(i) is nondecreasing. Greedily choose R(i) from the current verified prime anchor. The usual coordinatewise farthest-reach induction proves the minimum number of witness jumps. No assumption that they are consecutive is used.

For nested prefix caps, impose all prescribed endpoints (which can be preverified metadata) and run the greedy cover separately on each segment. This attains the exact minimum within the stated segmented wheel rule. If each right endpoint is already verified, subtract one per segment from the number of new primality checks. The count is not a global minimum among arbitrary arithmetic certificates, and using only finite small-prime filters cannot prove a uniform cap.

Replay efficiently by precomputing nearest larger and smaller wheel candidates for each of the two mod4 endings. For each tentative interval incrementally build its earliest prefix; then run the latest chain backward, stopping if any gap exceeds the cap. Since validity is monotone in the right endpoint, use exponential search and then binary search for the farthest valid endpoint. Each anchor's sequence is a marked chain, not independent gap minima.

## 3. Exact million-prefix census

Use the same eight original segments ending at indices 7884,15395,30747,61514,125575,256613,518330,1048576; base endpoint index4009 and caps 36,43,43,57,66,74,77,77. All measurements are on actual primes through 16,290,089; the wheel completion theorem verifies the caps from the selected actual anchors and supplied parity, not from all their known intermediate magnitudes.

| largest wheel prime P | exact number of anchor jumps | extra primality checks if eight right endpoints are supplied |
|---:|---:|---:|
| unindexed raw span |119743|119735|
|1 (indexed parity)|100484|100476|
|3|87733|87725|
|5|81153|81145|
|7|74607|74599|
|11|69678|69670|
|13|64545|64537|
|17|60331|60323|
|23|52540|52532|
|31|46726|46718|
|43|39498|39490|
|97|22421|22413|
|127|16949|16941|
|257|6950|6942|
|509|2131|2123|
|1021|399|391|
|2039|38|30|
|4093|8|0|

At P=13 the longest certified interval spans 654 integer units even though no cap exceeds half-gap77: the parity word and small divisors limit the location of every omitted prime in that interval. At P=97 the largest span rises to13,186, with up to1,118 intervening half-gap positions. At P=509 the largest span is460,024 with 33,331 gaps. The P=2039 result requires only30 extra primality witnesses beyond the eight endpoints. P=4093 is above sqrt(16,290,089), so complete trial sieve makes the candidates themselves actual primes; zero additional witnesses is expected, and this last line must not be presented as avoiding a full sieve. Earlier lines use only divisibility tests by the indicated small primes and actual anchor primality checks.

## 4. Transfer to the newer direct-seam prefix schedules

Hadamard's f=1 schedule needs an exact 3,803-gap head and 10,480 higher bits; f=0.7 reduces the head to2,060 with 12,265 higher bits. The same wheel witness algorithm can be applied unchanged to these new endpoint lists instead of the earlier parity-tail schedule. Counts below again include the right-endpoint witnesses, which can be subtracted if already supplied.

| P | direct-seam f=1 total (8 endpoints) | direct-seam f=.7 total (17 endpoints) |
|---:|---:|---:|
|1|100484|101348|
|3|87736|88527|
|13|64538|65040|
|43|39491|39758|
|97|22415|22591|
|257|6950|6991|
|509|2131|2145|
|1021|399|408|
|2039|38|47|
|4093|8|17|

At P>=1021 the two schedules have the same extra count after their endpoints are subtracted, first391 and then30, despite very different exact heads. The direct-seam height observations are independent data, not inferred by this cap transport.

## 5. Structural transfer and next exact target

The same earliest/latest envelope identifies uniquely determined labels at positions with E_k=L_k. It separates prime-ending and index information from remaining integer ambiguity; it can also give different upper bounds for different raw gaps rather than a single cap. It does not assert that the supplied parity tape/indexing is independently verified by the sparse witnesses.

- The [Recamán frozen landing interval](https://github.com/eliottcassidy2000/math/blob/2a4d175f35fdb1ca40975c97ffd6f900066dc66e/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md) shows a named barrier can force a whole subsequent low strand. Here the two named anchors make each greedy strand an exact extremal, with no lost individual position.
- The [four-tile rooted tournament memory](https://github.com/eliottcassidy2000/math/blob/2a4d175f35fdb1ca40975c97ffd6f900066dc66e/research/hadamard_metagraph_tree_squared_graceful_fibers_20261213.md) distinguishes an endpoint-marked fiber from the bare class. Here parity classes alone do not fix a cap: the exact endpoint and index marks permit the spliced integer extremum.
- The [two minimum Pell branches in the Mondrian 29-adic rounding law](https://github.com/eliottcassidy2000/math/blob/2a4d175f35fdb1ca40975c97ffd6f900066dc66e/research/mondrian-pell-exact-29-tower-both-minimum-orbits.md) retain separate phases rather than merging identical scale counts. Here earliest and latest strands are separate phases of a known ending word; marginal lower bounds are replaced by a single exact common splice.

Shannon's scarce-window multicover theorem applies to this stronger subinterval-closed reach model, so erasure protection can be priced separately. The remaining challenge for an infinite Gilbreath proof is to supply the same arithmetic constraints and strict height observations with a uniform argument, not merely increase the finite sieve cutoff.

## 6. Exact cutoff: cap certification is strictly weaker than reconstruction

For Hadamard's direct-seam f=1 schedule (eight named endpoints, exact head3803), binary search the increasing sieve prime cutoff using the exact envelope, with *no extra internal anchor*. The minimum cutoff for all eight caps is **P=3761**. At previous prime3739 the largest permitted half-gap is78 in the last prefix; at3761 it falls to77, and all other segment caps also pass. There remain **1,813 ambiguous prime positions** (earliest coordinate strictly below latest) at3761. The first cutoff for unique reconstruction of the entire indexed mod4 ending word is instead **P=4027**. At4021 exactly one position remains ambiguous: index1,044,150 may be 16,216,729=4027² or the actual prime16,216,741. The cap already passes on both. At4027 removing the composite forces the entire indexed sequence, even though this cutoff is slightly below the full square-root sieve bound.

The last cap violation at P=3739 is equally concrete. At index991316 the true consecutive pair is (15,340,943,15,341,047), half-gap52, but its allowed earliest/latest gap is (15,340,943,15,341,099), half-gap78. The latest chain has shifted several positions upward among consecutive ending-3 labels, using the composite 15,341,119=3761·4079 at index991320. Removing that one wheel candidate at cutoff3761 restores the cap. The adjacent earlier latest labels fall back to their actual values:
```
index    latest(P3739)  latest(P3761)
991316   15341047       15340943
991317   15341099       15341047
991318   15341107       15341099
991319   15341111       15341107
991320   15341119       15341111
```
This is a literal synchronized height ambiguity, not an apparent numerical match. The differing cutoff primes are exact within the specified wheel model: the predicates are monotone in P and the immediately preceding sieve-prime cut fails. All calculation uses integral candidate locations and exact ending labels. The distinction matters: the verifier needs only the cap, not complete recovery of each prime position, so the cheaper wheel can be used for the height argument.
