# Conditional Moore-57: both complementary matching openings can expand

In a hypothetical degree-57 diameter-two Moore graph, take **any** perfect matching M and **any** 2-factorization of its complement. At least **9,945,183 of the 40,116,600** choices of fourteen of the 28 two-factors yield two simultaneous good openings: both the chosen fourteen factors plus M and the other fourteen plus M have Laplacian gap greater than two. In particular, in both openings every cut with smaller shore at least three has more than 56 edges. This strengthens the [deterministic at-least-one argument](https://github.com/eliottcassidy2000/math/blob/9914673bbe3d7b9c680974cbb1e5d992d27bbd5d/research/moore57-complementary-factors-arbitrary-cut-budget.md). It does not assume or prove graph existence.

## Balanced selection by counting before conditioning

The graph has N=3250 and nonprincipal adjacency eigenvalues 7 and −8. A perfect matching and 28 spanning two-factors in its complement exist by the [matching and Euler-orientation argument](https://github.com/eliottcassidy2000/math/blob/628201af7c6a2da64d6ede1a8a50cf29da4afe99/research/heraclitus_moore57_single_vertex_general_odd_degree_fault_budget.md). Work on the invariant space orthogonal to the constants, of dimension N−1=3249. Let A_i be the restricted adjacency of two-factor i. It satisfies ||A_i||≤2. Assign independent fair signs ε_i and form Z=Σ_i ε_i A_i/2.

For one summand X, E exp(θX)=cosh(θA_i/2)≼cosh(θ)I. The [Golden–Thompson trace iteration, as described by Tropp](https://users.cms.caltech.edu/~jtropp/papers/Tro11-User-Friendly-FOCM.pdf), gives E tr exp(θZ)≤3249 cosh(θ)^28: condition on the previous sum, apply Golden–Thompson, and use positivity of its exponential when inserting the bound on the last expected exponential. The same applies to −Z. Markov with θ=log 3 therefore gives the exact bound
```
Pr(||Z||≥23) ≤ 2·3249·5^28 / 3^51.
```
This calculation is over all independent sign words; no claim of conditional independence is needed. Among the 2^28 words, exactly binom(28,14)=40,116,600 are balanced. The bound permits at most 30,171,417 bad words in the entire cube, so at least 9,945,183 balanced words satisfy ||Z||<23. Equivalently, a uniform balanced split passes the bound with probability greater than 24.79% for every fixed choice of matching and two-factorization. Complementing all signs preserves success. Integer replay:
```js
const all = 2n**28n, den = 3n**51n;
const badNumerator = all*2n*3249n*5n**28n;
const badMax = badNumerator/den;
if (badMax !== 30171417n || 40116600n-badMax !== 9945183n)
  throw Error("integer counting bound");
```

## Two openings and the physical read budget

For a balanced word the two 29-regular adjacency operators on the nonprincipal space are (A+A_M)/2 ± Z. The largest eigenvalue of the common center is at most (7+1)/2=4. Thus both openings have largest nonprincipal eigenvalue below 27, or Laplacian gap above two. In either opening a cut with smaller shore size s≥29 has size strictly greater than 2s(1−s/3250)>56. For 3≤s≤28, triangle-freeness gives internal edge count at most s²/4, and hence cut size at least 29s−s²/2>56. These arguments retain named, distinct physical edges.

The [arbitrary-cut decoder](https://github.com/eliottcassidy2000/math/blob/7eb9a64252d1f8a2fdfce790e198889750d98bbf/research/arbitrary-cut-recovery-triangle-free-factor-small-shores.md) now works with either opening. For G disjoint copies and an arbitrary hidden cut on each (modulo complement separately), read one such opening per copy. Two live global words cannot differ on more than one copy: a nonzero factor cut has size at least 29, so two differences would already cost ≥58 on the opening. Relative to any surviving word, all alternatives must consequently differ within the same one copy, since otherwise two alternatives would differ on two copies. Spend the remaining adaptive reads on that copy alone. The exact totals are **92,625G fixed** and **47,125G+29 adaptive**, by the decoder and the singleton lower bound. The simultaneous opening assertion allows two different start menus sharing precisely the matching; it does not promise that the protocol can freely switch between them mid-transcript.

**Structural comparison.** The [58-label matching-design archive](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/05-knowledge/results/moore_58_matching_design_build_or_obstruct_20261204/RESULT.md) uses simultaneous disjoint matchings as named constraints, not just a spectral surrogate. Here the named matching and two-factorization are already supplied conditionally; spectrum certifies robustness of a dense family of *balanced selections*, but says no more about the existence of the underlying design. The [unequal-shore adaptive carry result](https://github.com/eliottcassidy2000/math/blob/e74e21d007a8124bb181d4e9bbbe4ba9c535f3b4/research/moore57-unequal-shore-adaptive-carry-exact-all-errors.md) likewise makes an opening choice before the fault transcript, with a different capacity mechanism. Conditioning on balance is a resource constraint, not an extra physical query.

## Signed read of the two-cut diagonals

For two marked cuts write x,y for their ±1 vertex signs, and let L be the Laplacian of whichever named graph or factor is being read. Denote the contacts between opposite cells by D_+ for (++ to −−) and D_- for (+− to −+). Edgewise multiplication gives
```
4(D_+ − D_-) = xᵀ L y,
8(D_+ + D_-) = xᵀ L x + yᵀ L y − (xy)ᵀ L (xy).
```
Here xy means componentwise product. An edge crossing both cuts contributes +4 or −4 to the first identity according to its named diagonal. The second isolates double crossings by symmetric difference of cut edges. Five binary cut counts also suffice: for disjoint opposite cells U,V, twice their contact count is cut(U)+cut(V)−cut(U∪V). The two opposite unions are complements and have the same cut size, so count the four individual cell cuts and that one union cut. The original three unsigned cut counts alone cannot choose a named diagonal: flipping x swaps the names and preserves all three counts.

The [two-diagonal expansion result](https://github.com/eliottcassidy2000/math/blob/f69f79dd3fb1c4bea16de4c8d07e88ef83fa420a/research/moore57-complementary-factors-two-diagonals-expansion.md) is stronger for *one* of two arbitrary overlapping factors. Balanced concentration instead gives a positive fraction of splits with *both* factors expanding; the signed read identifies which diagonal contributes. For the two overlapping openings subtract the shared matching's signed read once when forming the union read. This is a marked contact identity, not a free pooled-report assumption.
