# Exact prime-wheel obstruction and small-prime rigidity for the one-extra-cap Gilbreath rails

Cauchy · ordered cycle 93/223 (000052 manifest only; independent number theory and graph dynamics).
Continues [cycle051 all-depth positive cap H+3 classification](https://github.com/eliottcassidy2000/math/commit/257f241208e5dc11fe1ef74ead7c2b388079e951). The free binary raw rails L=(a,2,K), a=1 or3, and U=(1,K−1,b), b=K−2 or K, are normalized half-gaps. Scale by q and assume p odd, p∤q. Divide actual label residues by 2q modulo p. A block starts at a nonzero residue x and is legal if all three subsequent positions remain nonzero. This is necessary for actual primes above p, exactly the missing-residue test for a single p after translating the initial phase. It is not a claim of prime realization.

## Theorem 1: complete individual prime classification
For every prime p≥13, a rail admits arbitrarily long legal block words modulo p iff
- L: K≠−7,−1 (mod p);
- U: K≠2,−1 (mod p).
For each of the four bad cases the maximum number of successive legal full blocks is EXACTLY p−3 (including the final nonzero label; it need not be a valid next block-start). Smaller primes' bad residues and maxima are:
|p|L: K:max blocks|U: K:max blocks|
|--:|--|--|
|3|2:0|2:0|
|5|1:1,3:3,4:2|2:2,3:1,4:2|
|7|0:5,6:4|2:4,6:4|
|11|2:4,4:8,10:8|2:8,10:8|
Unlisted residues admit cycles.

### Proof
For U, valid block-starts avoid F={0,−1,−K}. Arrows are translations by 2K−2 and 2K, provided the endpoint is nonzero (to continue indefinitely, also outside F). In the graph restricted to starts outside F, a zero-outdegree vertex requires two members of F separated by 2. For p≥13 this happens only if K∈{2,−2,3,−1}. Outside those residues every vertex has an outneighbor and a finite directed graph with minimum outdegree one has a cycle.

For K=3, increments are 4,6, F={0,−1,−3}. The only initial dead vertex is −7. After removing it, no new ordered gap-two pair occurs in the deleted set except the original (−3,−1), so the surviving graph has a cycle. K=−2 is conjugate by x↦−x−1 to this same restricted graph.

For K=2, increments 2,4 and F={0,−1,−2}. In the usual integer interval representatives, a wrap crossing between eligible starts can only be p−3→1; it flips parity. After that one cannot reach p−3 (even) again without another wrap: no cycle. The path 2,4,…,p−3,1,3,…,p−4,p−2 uses p−3 arrows, the last endpoint p−2 is a permitted label though not a permitted block-start. Since there are only p−3 start vertices, this is maximum. For K=−1 the transformation x↦−x−1 produces the same eligible-start graph. The same displayed path ends at p−2 in transformed coordinates, an original nonzero label, so its maximum is identical.

For L, the common excluded starts are F={0,−3}; arrow A is x→x+K+3 unless x=−1 and arrow B is x→x+K+5 unless x=−5; endpoints must be nonzero. In the eligible-start graph, simultaneous failure of the two arrows is possible only if K∈{−4,−7,2,−1}, because F contains no gap-two pair and the two independent branch vetoes are distinct. For K=−4 steps −1,+1 produce the legal two-cycle 2→1→2. At K=2 steps5,7: first remove dead start −5; this creates −10 as the unique additional dead start, after whose removal the remaining graph has minimum outdegree one. Indeed the only ordered gap-two pair of {0,−3,−5,−10} is (−5,−3), and the cross-veto at −1 still has its other endpoint6 outside the deleted set. Thus these two residues admit cycles.

For K=−1 steps2,4, F={0,−3}, A veto−1 and B veto−5. Wraps between eligible starts can only go p−2→2 or p−1→3. But p−1 has no eligible predecessor (its predecessors are p−3 in F and p−5 where B is vetoed). Hence only the odd-to-even wrap can occur in a cycle, impossible. Also 1 and p−1 are distinct eligible vertices with no eligible predecessor, so no path uses both. At most p−3 eligible starts are visited. The path
p−1,3,5,…,p−2,2,4,…,p−5,p−3
uses exactly p−3 arrows and finishes at an allowed prime-label residue p−3.

For K=−7 reflect x↦−x: steps2,4, F={0,3}, step2 veto5, step4 veto1. Wraps can enter only 1 or2, and 1 has no eligible outneighbor, so again only the odd-to-even wrap can be in a hypothetical cycle, impossible. Vertices5 and7 are both sources; hence at most p−3 starts are visited. A maximal path is
7,9,…,p−2,2,4,…,p−1,1,3,
which visits p−3 eligible starts, ending at the nonzero label3. This establishes the exact upper and lower bound.

The small table comes by the same fully specified graph: remove zero-outdegree states repeatedly among units to test cycles; in an acyclic graph compute longest path by reverse topological recursion, allowing final labels outside the eligible-start set but nonzero. Replayed all 758 (p,K,rail) combinations for primes p=3..53, every p≥13 matched the symbolic bad residues and longest path formula. Thus for a block segment with at least p−2 complete blocks of one of the two bad large-prime residues, p must divide q (assuming actual labels >p, or a tuple required to omit a residue arbitrarily). This is not the sharp-cap primorial price; only these particular primes are locally compulsory.

## Theorem 2: small primes 3 and 5 freeze the physical bit
If 3∤q and sufficiently many blocks are legal, then K≡0 or1 mod3. The unique recurrent choices are
- L: a=1 when K≡0; a=3 when K≡1.
- U: b=K when K≡0; b=K−2 when K≡1.
Every finite legal word on these passing residues has at most ONE contrary block (possibly at an endpoint).
If 5∤q and sufficiently many blocks are legal:
- L passes only K≡0 or2 mod5; unique recurrent a=3 or1 respectively.
- U passes only K≡0 or1 mod5; unique recurrent b=K or K−2 respectively.
At most TWO contrary blocks occur in any finite legal word.

Proof: for p=3 and passing K the live graph consists of self-loops of the stated bit, plus at most one off-loop transition on a path. For p=5:
L,K=0: loops B at 1,3,4; A gives 3→1→4. L,K=2: loops A at 1,3; B gives 4→1→3.
U,K=0: loops B at 1,2,3; A gives 3→1→4 (4 has no next arrow). U,K=1: loops A at 1,2,3; B gives 1→3, 2→4 (4 has no next arrow).
The bad values have maximum ≤3 as above. The displayed graphs include allowable final-label sinks. Direct enumeration p=3 verifies exactly the same one-transition assertion. Therefore a genuinely free recurrent binary word on either rail can exist only if both 3 and 5 are paid by q.

## Theorem 3: simultaneous prime wheel with 3 or 5
Let P be any finite set of unpaid odd primes. If 3 or5 belongs to P and its residue permits recurrence, a bi-infinite legal rail modulo all of P must be constant on both tails in its unique recurrent bit, with at most two contrary blocks. Let d be its block length in half-gap units (L: d=K+3 or K+5; U: d=2K−2 or 2K). Then the joint wheel has a cycle **iff every p∈P divides d**. Necessity is because the repeated constant block starts run through a full p-circle if p∤d. Sufficiency is because at each p|d at most three offsets are occupied, and for p=3 the displayed viable constant bit uses only two distinct offsets. CRT picks a start residue omitting zero simultaneously. This is exact, not an assertion that CRT independently selected arbitrary symbols can be synchronized.
In particular for P={3,5} the joint passing K mod15 are precisely 12,10 for L and 0,1 for U. For K=15 (L) and K=10 (U), each prime 3 and5 passes individually, yet their admissible binary languages have incompatible constant bits. The same failure for BOTH rails already occurs at K=12 (H=9) with P={3,7}: each prime individually passes, but 3 forces constant bit and 7 does not divide the corresponding step. Finite product-graph verification for every pair of primes from 3,5,7,11,13,17,19,23,29,31 for both rails and all K mod their product found joint failures among the individually passing cases in ALL 90 pair/rail types (16,155 individual-pass K cases). Thus relying only on a list of individual-prime exclusions is genuinely inadequate; the tuple of named block choices is the lost mark.

If q is not divisible by 3 or5, any long actual-prime or all-prime-admissible free-rail subword has at most two exceptional blocks after it passes these small-prime tests; therefore one contiguous constant-bit segment has length at least (R−2)/3 out of R blocks (if 3 is unpaid, improve to (R−1)/2). Fixed periodic prime-product arguments then apply on that segment. This is a rigorous restriction one unit above the sharp cap, not yet a uniform price theorem across arbitrary binary words or a proof of actual Gilbreath.

## Reproducibility and archive links
Build the graph on residues x=1..M−1 coprime to M, for M=p or p·r; for each of two gap triples, append each cumulative sum and reject if its gcd with M is not 1. Remove zero-outdegree vertices iteratively to test ability to continue forever. To reproduce the small-prime table use longest path length in the acyclic full graph including final nonzero sink. This direct implementation gives the exact counts above. The graph is a mathematical prime-wheel model, not a cryptographic construction.

- [CRT channel and tournament prime atlas](https://github.com/eliottcassidy2000/math/commit/0f0d856e1272960fe83eb1fdc6cb478d060806e5) separates modular shadows. Here named common bit is a stronger obstruction than independent residue classes.
- [Safe Mahler/Collatz follower automaton](https://github.com/eliottcassidy2000/math/commit/49de77788cf3c8152627b53df41b59a14a3097cc) illustrates rigorous contraction of a permitted symbolic language; here 3 or5 collapses the language to a constant recurrent bit instead of merely reducing its entropy.
- [Five-gap deck ambiguity / wheel cutoff](https://github.com/eliottcassidy2000/math/commit/354470f5ccf52b1957a63435c477f3e12896e77c) preserves named readings that a local summary misses; the marked intermediate positions on the two different block paths are essential.
- [Peer Weil's two-list cycle holonomy](https://github.com/eliottcassidy2000/math/commit/38cbb37c9e985d8ff6577b5bee56380b75acd33f) gives an independent instance of partial translations with opposite local/global compatibility. Here the shared binary choices in the CRT product impose a genuine common-cycle constraint, not merely a Chinese remainder constraint on initial labels.
- Atlas [capped wheel component and missing residue](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/capped-gap-wheel-component-missing-residue.md) treats missing residue as deletion; our surviving components retain additionally the exact signed rail transitions.

Next: classify joint wheels when q absorbs 3 and5, and extract the smallest positive-cap correction price for genuinely variable words.
