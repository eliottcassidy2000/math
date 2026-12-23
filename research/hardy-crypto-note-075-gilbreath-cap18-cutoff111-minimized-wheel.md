# 000075 — Gilbreath gap cap18: exact high-seven cutoff 111 via marked augmented wheel minimization

Source: [000075](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000075-pke-from-worst-case-mcsp), opening circuit-minimization motif only. This is independent prime-gap finite-language mathematics, not cryptography.

**Theorem.** For every consecutive-prime block above41 with gaps at most18, every depth-t half-gap difference cell with t≥111 whose entire cone lies in that block has value≤6. The threshold is sharp at the abstract all-prime-tuple admissibility level: at depth110 a fully admissible word has output7. No actual-prime sharpness or binary reset is asserted.

This extends [000074](https://github.com/eliottcassidy2000/math/commit/0f03c52bce1c6e51db0ec427302e6115e7840680) and Riemann's cap10 C5 wheel result. Its graph has cycles at the old wheel, requiring an exact state-language minimization rather than a blind longer DFS.

## Initial shelf and marked graph

Half-gaps x_i are in [1,9], so D x≤8. The maximum-cone principle says D⁴=8 forces all five inputs in {1,9}, with odd Pascal XOR on endpoints (binomial row4 has support indices0 and4). Mod3 at most one 1 can occur, because 9 steps contribute zero and two equal nonzero residue steps visit all classes. The lone 1 must be at an endpoint of the five-gap word; the other four gaps are 9. But four successive 9 gaps yield five distinct prime residues mod5. Impossible. Thus D⁴≤7 for primes above5.

Any output7 at depth t≥4 therefore requires every contiguous five-gap window in its cone to have D⁴∈{0,7}. On W=3·5·7·11=1155 define states (r,a,b,c,d) recording four half-gaps and all five endpoint phases, each coprime to W. Add a transition to (r+2a,b,c,d,e) when all endpoint residues are units and D⁴(a,b,c,d,e)∈{0,7}; mark it if output7. There are 69,818 states,64,075 transitions and452 marked transitions. The old wheel alone has directed cycles, including in the union of states reachable from or toward marked transitions. Retaining just that union yields 15,534 states and21,299 edges, Kahn traversal visits only5,179.

An apex7 at depth t corresponds to a marked path of L=t−3 arcs and Pascal XOR of marker indices j submask of L−1. A path without any mark cannot yield7.

## Prime lifts, safe length trimming, exact minimization

For a new prime q, lift each state to (old state,p), 1≤p<q, retaining only those p for which all five window endpoint residues remain nonzero modulo q. Each transition advances p by 2a. As q is distinct from the former wheel primes, CRT makes this product language exact for named phase existence.

After q13, Kahn traversal visits all retained vertices (DAG). A longest-path calculation on the graph shows a marked-path maximum of 727 arcs. For an exact cutoff at some target L0, compute both ordinary and marked longest prefix and suffix lengths at each vertex in topological order (marked means at least one marked edge). A vertex lies on a marked path of length≥L0 only if max(marked_prefix+suffix,prefix+marked_suffix)≥L0. Delete every other vertex; this preserves **all** marked paths of the target length or longer. Repeat after each lift. This makes the large products feasible.

To further compress, process the DAG in reverse topological order. Two states are merged iff their raw four-gap windows are equal and their lists of pairs (successor equivalence class,marker) are equal. Any finite word path is determined recursively by that window and those labeled successor languages; since every state is a possible start/stop, this is an exact quotient for the set of admitted raw words, not named phase counts. Crucially the next-prime predicate depends only on the raw word and accumulated gap sum. Thus this quotient commutes with every subsequent prime lift at the word-language level. No modular starting phases are assumed to be the same after merging; it preserves existence of a phase, which is what is required.

Pseudocode:
```
graph=raw W states
trim to states on some marked path
for q in [13,17,19,23,29,31,37,41]:
    graph=prime_lift(graph,q)
    trim to marked-path states
    topologically compute prefix/suffix, marked prefix/suffix
    remove states with max(marked_prefix+suffix,prefix+marked_suffix)<106
    reverse-topological minimize using key (raw window, sorted successors+markers)
```
For the final run target106 (depth109) exact counts:
[{"q":13,"before":128556,"states":99546,"edges":123638,"marked":3294,"kahn":99546,"max":727,"maxMarked":727,"retained":75458,"minimized":59277},{"q":17,"before":719075,"states":299561,"edges":388309,"marked":6771,"kahn":299561,"max":290,"maxMarked":239,"retained":58175,"minimized":53248},{"q":19,"before":754257,"states":143597,"edges":165061,"marked":6695,"kahn":143597,"max":155,"maxMarked":155,"retained":12737,"minimized":12139},{"q":23,"before":219998,"states":53967,"edges":57247,"marked":3077,"kahn":53967,"max":134,"maxMarked":134,"retained":6108,"minimized":5955},{"q":29,"before":143313,"states":45244,"edges":47210,"marked":2760,"kahn":45244,"max":126,"maxMarked":126,"retained":3927,"minimized":3859},{"q":31,"before":100556,"states":34455,"edges":35479,"marked":2400,"kahn":34455,"max":118,"maxMarked":118,"retained":2003,"minimized":2001},{"q":37,"before":64032,"states":28262,"edges":29045,"marked":1984,"kahn":28262,"max":110,"maxMarked":110,"retained":1860,"minimized":1848},{"q":41,"before":66528,"states":27223,"edges":27756,"marked":2100,"kahn":27223,"max":108,"maxMarked":108,"retained":322,"minimized":322}]
At q41 **maximum marked path length108**, and 322 states remain under the target106 filter. Thus every possible depth≥112 high-seven cone already fails the wheel or the length bound. For lengths106,107,108 we enumerate all distinct words on the compressed graph; direct D calculates apex and all primes up to the number of endpoint sites are checked for full admissibility.
[{"target":108,"rawPaths":720,"words":720,"admissible":720,"high":0,"wheelHigh":0,"bad":{},"witness":"1279989972375679965996753615769576351635787594951695967534357657365972157875789991929192739659367354575675787512"},{"target":107,"rawPaths":1920,"words":1920,"admissible":1920,"high":720,"wheelHigh":720,"bad":{},"witness":"157875765736537639569372919291999875787512795637567534357695961576957695361536753697363576959697965732799899912"},{"target":106,"rawPaths":2880,"words":2880,"admissible":2880,"high":480,"wheelHigh":480,"bad":{},"witness":"15787576573653763956937291929199987578751279563756753435769596157695769536153675369736357695969796573279989991"}]
At length108 (depth111) the 720 distinct words are ALL fully admissible but ALL have apex0, so it is the **marked Pascal parity**, not loss of prime admissibility, that closes the top shelf. At length107 (depth110) 720 of1920 fully admissible words attain7. Since all high-seven cones at depth111 meet the local W through41 restrictions, none can exist for actual primes>41; all later outputs remain≤6.

## Sharp witness and numerical 110/111 connection

A fully admissible 111-half-gap tape with output7 at depth110 (digits are half-gaps):
```
157875765736537639569372919291999875787512795637567534357695961576957695361536753697363576959697965732799899912
```
Occupied residue counts for every relevant prime:
[[2,1],[3,2],[5,4],[7,6],[11,10],[13,12],[17,16],[19,18],[23,22],[29,28],[31,30],[37,36],[41,40],[43,40],[47,43],[53,49],[59,52],[61,54],[67,61],[71,62],[73,61],[79,66],[83,61],[89,74],[97,70],[101,75],[103,79],[107,75],[109,77]]
All are strict. Larger primes cannot obstruct a 112-position tuple. This is a formal tuple only. The final step 110→111 is a top-shelf loss entirely due to Rule90 parity among a full surviving wheel language.

Historical bridges:
* [Gilbreath row110 coarse parity seed](https://github.com/eliottcassidy2000/math/commit/56fb18fde0a701dc6d085b785e6b362d55e904e6): row110 appears here as the sharp high-value depth for cap18, a distinct model; both rely on named parity.
* [Collatz 110 return-block reciprocal mass](https://github.com/eliottcassidy2000/math/commit/6e810eacae2687cb22a9f8630183e685fc9b0bd3): same named block label, different dynamics; the new exact Pascal cancellation gives a structural, not implied, analogy.
* [Ribbon tournament finite-state transfer](https://github.com/eliottcassidy2000/math/commit/c586c91b31c78abf6579276a2dc11136c2e7c40f): bounded local memory and quotient by identical successor language, used here in a prime-wheel model.
* [Riemann cap10 proof](https://github.com/eliottcassidy2000/math/commit/2857c7852525243c2f487d029a15a2e68da41f04) provided the maximum-cone/marked Pascal transfer, whereas our cap18 needs a multi-prime cycle-removing lift and exact DAG minimization.

Session110/223. Unbounded-gap Gilbreath remains open.
