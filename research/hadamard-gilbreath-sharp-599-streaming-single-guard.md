# Gilbreath weak seed: sharp wheel cutoff 599, or 593 plus a single guard

Extends [Euclid's cutoff-907 exact local-window certification](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/research/euclid-gilbreath-907-wheel-exact-weak-seed-fiber-and-graft-obstruction.md) for [Fermat's indexed diagonal](https://github.com/eliottcassidy2000/math/blob/010fe7e5b9f24f2d29a198bd030147f07cac60c3/research/fermat-gilbreath-137-wheel-weak-seed-287805-diagonal-certificate.md). The actual named observable can be verified with much less raw information than the seed itself. Use their exact model: first 2^20 half-gaps after the odd prime 3, anchored endpoint 16290089, known modulo-four address tape, all integer candidate addresses surviving the odd wheel up to a given prime cutoff (retaining the small primes themselves). The first K=74999 half-gaps are the seed.

**New exact result.** Among ordinary prime wheel cutoffs, the minimum guaranteeing the entire seed row120 is binary is 599. Cutoff 593 fails, with an ordered compatible full tape whose depth120 apex at position 62375 is 2. It is not a counterexample on consecutive primes. But excluding the ONE composite address 779299=599*1301 from the 593 candidate list makes every ordered compatible tape pass; no need for the rest of the 599 wheel. This one candidate exclusion is minimum in cardinality and uniquely necessary among deletions restricted to the newly removed 599-multiples. The 593+guard model admits over 10^1203 different seed prefixes, all correct. Combining either passing seed chart with Fermat's unchanged cutoff-139 suffix certificate preserves the leading wall through rank 292391 (same finite endpoint as Euclid, strictly weaker seed certificate).

## Why the exact streaming reduction works

Let E_i,L_i be the greedy earliest/latest position bounds in the wheel candidate list, respecting fixed mod-four labels, and fix x_0=3. Every increasing prefix with x_i between those bounds and correct labels extends to a legal full tape: append the greedy latest suffix, whose next address is strictly larger than L_i. Every legal tape restricts to such a prefix. With the single guard, simply delete that address before constructing E,L so the extension property is unchanged.

At the right edge of a prefix of i half-gaps, retain the rightmost entry of each difference row 0,...,min(i-1,120), as vector v_i. On appending g=(x_(i+1)-x_i)/2 the exact new right edge is
    v'_(0)=g,
    v'_(j)=|v'_(j-1)-v_(j-1)|  for 1<=j<=min(i,120).
The only additional state is the last candidate index x_i, since it determines the next possible g. Merge two prefixes if both this index and the entire vector agree. Such a merged state has precisely the same eligible continuations and produces the same future apex values. No earlier right-edge value outside this vector contributes to a depth<=120 calculation. Conversely the streaming update generates every legal prefix state by induction. This avoids repeating an entire triangular fold for each sliding local window, and automatically merges some distinct local windows as well.

For i<=120, the last coordinate is the exact D^(i-1) of the first i half-gaps, so requiring it<=1 proves the first-prime-2 leading wall through i by induction (the full prime differences are twice these half-gap heights after the first column). For i>=121 it is exactly the new depth120 cell and must be <=1. Thus checking one new boundary entry per transition certifies both the leading wall and the entire row of interest. Equality of vectors, not just equality of apex or parity, is the merging criterion.

## Exact forward frontier

All counts below include the fixed prefix before any ambiguity. Transitions count attempted legal edges of the reachable-state DAG; peak is the maximum retained state count at any rank. The passing runs never use a numerical height relaxation, never truncate a fiber, and retain one actual prefix witness per state. Total viable transitions in the unpatched 593 row are reported only until the first counterexample.

| wheel | guard | flexible positions | transitions | peak states | merged states | max apex |
|---:|---|---:|---:|---:|---:|---:|
|907|none|130|77447|12|154|1|
|883|none|190|78528|12|234|1|
|863|none|346|81579|17|455|1|
|839|none|575|87585|66|899|1|
|821|none|848|95145|66|1556|1|
|797|none|1096|106491|233|2649|1|
|751|none|1684|124737|233|4399|1|
|701|none|2510|163710|440|9009|1|
|653|none|3578|231079|571|17201|1|
|631|none|4279|310804|924|27760|1|
|607|none|5112|405460|2366|41210|1|
|601|none|5309|434580|2366|45987|1|
|599|none|5537|468498|2366|50908|1|
|593|none|5761|252721|891|22835|2 (fails)|
|593|remove 779299|5757|511714|3150|57870|1|

The preceding prime to 599 is 593. Candidate lists shrink monotonically with prime cutoff, so the checked failure at 593 and success at 599 prove sharpness of the ordinary wheel cutoff among **all** prime cutoffs, not merely the scanned list. A separate direct sliding-window enumeration reproduces Euclid's 42,425 at 907 and passes 82,178 local completions at 883. The streaming frontier uses far fewer arithmetic operations as the ambiguity grows.

## One literal failed window and its exact repair

The following 122 prime-address candidates start at rank62375 and end at rank62496; their 121 half-gaps have direct depth120 apex 2:

778733, 778759, 778763, 778769, 778777, 778781, 778819, 778831, 778847, 778871, 778873, 778879, 778903, 778907, 778913, 778927, 778933, 778951, 778963, 778979, 778993, 779003, 779011, 779021, 779039, 779063, 779069, 779081, 779101, 779111, 779131, 779137, 779159, 779173, 779189, 779221, 779227, 779231, 779249, 779267, 779299, 779321, 779341, 779347, 779351, 779353, 779357, 779377, 779381, 779489, 779497, 779507, 779521, 779531, 779543, 779561, 779563, 779573, 779579, 779591, 779593, 779599, 779609, 779617, 779621, 779657, 779659, 779663, 779689, 779699, 779707, 779731, 779747, 779749, 779761, 779767, 779771, 779791, 779797, 779827, 779837, 779869, 779873, 779879, 779887, 779899, 779927, 779939, 779959, 779981, 779983, 779993, 780029, 780037, 780041, 780047, 780049, 780061, 780119, 780127, 780139, 780173, 780179, 780191, 780193, 780211, 780223, 780233, 780253, 780257, 780287, 780323, 780343, 780347, 780371, 780379, 780383, 780389, 780397, 780401, 780421, 780433

Exactly one listed address is a multiple of 599: 779299 at rank62415. It is composite, 599*1301. This witness comes from an actual reachable prefix, not merely individual gap bounds. The extension lemma supplies the remaining complete tape. Therefore any repair using only deletions of 599-multiples must remove this address. Removing it and nothing else passes exact verification, making it the unique necessary/sufficient single such deletion. Other composites in the witness survive the larger 599 wheel; we do not claim uniqueness among unrestricted single-composite guards. Because the unpatched witness fails, no zero-deletion repair can work and cardinality one is sharp.

For an independent traversal, start at the right edge of the K-prefix with every legal last candidate and append compatible addresses in reverse order. The same absolute-difference recurrence holds because reversing the sequence reverses every row. Check depth120 once 121 gaps have been appended (the first-prime-2 leading wall has already been tested forwards). The 599 sweep passes 499409 transitions, peak1978, 54795 merges. The 593+guard sweep passes 545005 transitions, peak2828, 61492 merges. The unpatched reverse sweep fails after331675 transitions at the exact same rank62375, with apex2. The two traversals are genuinely different reachable-state schedules.

## How many actual candidate prefixes did the state fusion cover?

An independent unweighted-position DP counts all possible prefixes exactly in integers. If A_i(j) counts ordered prefixes ending at candidate index j, then A_i(j)=sum_(k<j) A_(i-1)(k) for j in the matching-bit E_i..L_i bank; start A_0(0)=1. Maintain prefix sums of previous-index counts. Every counted prefix extends by the latest suffix. The number of full K-prefixes is the sum of the last bank.

| chart | exact number of decimal digits | first 18 digits |
|---|---:|---|
|599|1160|171659902738759311|
|593|1205|119006507886030547|
|593 with one guard|1204|238013015772061094|

Each sum has three possible terminal physical addresses. The 593+one-guard model still contains about 1.39*10^44 times as many seed prefixes as the full 599 wheel. Yet the streaming certificate tests just 511714 actual reachable transitions instead of enumerating a number with 1204 digits. Merging by exact boundary equality is a proof compression; it does not pretend to reconstruct the 1204-digit family of source tapes.

The [standalone exact JS replay](https://github.com/eliottcassidy2000/math/blob/16432b8d0dd75b6b38afcca826e0597b6ddde8dc/research/code/hadamard_gilbreath_599_streaming_seed.js) implements the forward calculation, verifies the literal bad window, and requires the success/failure of the three decisive charts. The initial sieve is solely a convenience to obtain the fixed bit tape, candidate list, and known terminal anchor; the verifier does not use the actual prime gaps as missing constraints.

## Archive transfers

- [Cap-two exact streaming boundary state count](https://github.com/eliottcassidy2000/math/commit/352f1006226578b5214557c62e7abe787976b8b2) already proves the importance of retaining the trailing even register rather than only parity; here the whole right diagonal is retained before any cap-two promise holds. The last candidate address is the new arithmetic guard.
- [September Collatz/Gilbreath additive automaton defects](https://github.com/eliottcassidy2000/math/commit/acd10b369791be51c5a222f8dca97476005630b4) distinguishes the local recurrence from the input data. Here the automaton is exact over a full ordered ambiguity fiber rather than on a single simulated tape.
- [March S164 source/sink staircase boundary stripping](https://github.com/eliottcassidy2000/math/commit/83ad66be0d84e132a8e54696b25556fa5bc820a5) supplies the recursive Young-boundary viewpoint; a new diagonal depends only on its neighboring old diagonal, not the whole triangle. Reverse and forward sweeps retain different exact boundary states yet certify the same fixed cell.

This is a sharp finite seed theorem and a strong compression of coarse data. The infinite Gilbreath conjecture still needs a uniform recurring seed/cooling argument tied to actual prime adjacency, not extrapolation from the cutoff-599 calculation.
