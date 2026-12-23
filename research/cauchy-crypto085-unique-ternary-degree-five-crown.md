# The only generic equally-spaced ternary degree-five carrier is the twelve-vertex crown

Cauchy · ordered cycle 126/223 (000085 heading only; independent graph/arithmetic). Completes the sole higher-degree window left in cycle084: ternary generic charts are impossible at degree4 and ≥6, but degree5 actually survives, in a unique normalized finite carrier. The construction gives actual prime-factor banks unconditionally via the earlier Liu short-AP method.

## Reduce any number of registers to at most four

Assume a simple connected 5-regular graph with globally distinct equally-spaced ternary address vectors and equal first/second moments of the corresponding generic linear offsets as polynomials in independent weights. Normalize each coordinate affinely to {-1,0,1}; constant coordinates can be discarded. The common first/second moment matrices then agree at every vertex. Cycle084 showed each nonconstant coordinate has multiplicities 2,2,1.

At a fixed vertex consider the five row words. Center their coordinate columns by their common means. They span a space of dimension at most four, since each column sums to zero. Choose a basis among the actual coordinate columns. Every other coordinate is an affine linear combination of those selected coordinates on this vertex. The sum of squares of the residual of this affine identity is determined entirely by the common first/second moment matrix; it equals zero at the chosen vertex, so equals zero at every other vertex. Hence the affine identity holds globally, and the chosen ≤4 coordinates retain ALL distinct physical words. If fewer than four, pad by repeating an existing coordinate (moment equality and word distinctness untouched). Reflect each coordinate if necessary so that its singleton digit is 0 or +1. We may therefore classify a finite universe of four-column ternary words with these normalized marginal types. This reduction excludes the possibility of evading a finite census using arbitrarily many extra registers.

## Exhaustive finite classification and explicit carrier

Use words encoded in base3 with digit shift +1, i.e. id=27(b1+1)+9(b2+1)+3(b3+1)+(b4+1). Since the 5 words at a vertex are distinct, sort them increasingly. Its first coordinate is either (-1,-1,0,1,1) or (-1,-1,0,0,1). Each of the other columns can be any of 60 length-five ternary strings with multiplicities 2,2,1 and singleton 0 or +1. Iterate the two first columns and these 60³ remaining column choices; retain strictly increasing word IDs only. Bucket by the tuple of four singleton digits and six cross-column dot products. Singleton digits determine all first and diagonal second moments, so this is an exact common-moment key.

Census:
- 106,304 distinct normalized five-word sets, 82,888 complete first/second moment classes.
- A simple degree-five graph needs at least six distinct local word sets. 56 classes have at least six lists. All other classes excluded immediately.
- For each eligible class, repeatedly peel any list for which a word has no partner list sharing exactly that word. 106,208 total lists eliminated (including the initial small-class cut); exactly 96 survive, spread over 8 classes of 12 lists each. No later deletion occurs.
- All eight surviving Gram matrices are 5 I_4−s s^T for s∈{−1,1}^4 modulo simultaneous sign reversal, singleton digits all zero. These matrices are positive definite (eigenvalues 5,5,5,1), hence no rank≤3 padded chart could have survived. Four independent registers are rigorously necessary.

The canonical class s=(1,1,1,1) is:
```
 7 20 51 59 63
 8 19 51 57 65
 5 24 47 61 63
 5 25 45 60 65
 8 21 47 55 69
 7 23 45 56 69
11 25 33 59 72
11 24 35 57 73
15 23 29 61 72
17 21 29 60 73
15 20 35 55 75
17 19 33 56 75
```
Every one of the 30 IDs occurs in exactly two lists. No two lists share more than one ID. Taking the 12 lists as vertices, joining the lists bearing each ID, gives a connected simple 5-regular graph. Number rows 0..11, shores (0,3,4,7,8,11) and (1,2,5,6,9,10). The omitted perfect matching consists of (0,9),(3,10),(4,6),(7,5),(8,1),(11,2). Thus the graph is exactly **K6,6 minus a perfect matching**, the 12-vertex crown. Any actual graph using a member of this class must include the unique partner for every word and hence all 12 vertices by connectivity. Reflections of individual coordinates carry the canonical 12 lists into the other seven classes (their transformed keys exhaust the eight survivors). Consequently the crown is the unique simple generic equally-spaced ternary degree-five carrier, even allowing arbitrarily many redundant registers. The classification is for equally-spaced alphabets; arbitrary unequal spacing need not transform affinely to these digits.

The physical label set has a particularly nice tetrahedral structure: six words of four nonzero signs with two plus and two minus; twenty-four words with exactly one zero and the remaining three signs not all equal. All 30 words occur. The first six form a perfect matching in the crown (one in every vertex star); the other 24 are the zero-marked ternary seams. This is an actual 6+24 partition, not a numeric conjecture.

## Actual unbounded prime-factor banks in degree five

Use four scalar weights (27,9,3,1); the resulting offset x for each word ID is id−40. All 30 offsets are nonzero and distinct, between −35 and +35. Every star has offset sum 0 and squared norm
(27,9,3,1)(5I−J)(27,9,3,1)^T = 5·820−40² = 2500.
Thus common first two moments, exactly the half-moment requirement for degree five. In a prime AP of length 71 centered at prime t, with positive step d, assign q_e=t+d x_e. Every vertex product is
n_v=t^5−1250 t³ d² + O(t² d³)
for d=o(t) with fixed offsets. If d=O(t^η) for η<1/6, the width O(t²d³) is o(t^(5/2)), the Andrica scale for these degree-five marked products. (This is natural comparable-factor scale, not the cubic rough cutoff.)

The two shores have identical total products, and exact equal additive sums because e1=0, e2 fixed, e3=p3/3, e4=p2²/8−p4/4, e5=p5/5−p2 p3/6 on offset five-lists and the individual edge powers sum equally on both shores. Simplicity and distinct labels give distinct products and minimal square dependency.

Apply [Liu short-prime-AP theorem and our selected-bin/common-center packing](https://github.com/eliottcassidy2000/math/commit/11114c3debf7d75d8c012c909c5d4e75b8af68c3) with L=71 and a sufficiently small positive η. Since all offsets nonzero, the unused central prime t is common to many APs without being a physical factor. For one center any used factor determines at most 30 steps (one per named offset); greedy removes at most 900 candidate steps per selected copy. Hence unconditionally unbounded factor-disjoint crown banks exist in a single width O(P^(2/5+ε)) interval for any ε>0, with P∼t^5 and ε<1/10 for strictly sub-Andrica width. Neither the interval anchor nor a prime gap is asserted. This is a genuine generic-ternary degree-five success beside the failures at 4,6,7,… .

## Reproducible census outline

Enumerate all 3^5 length-five column strings, check the count vector sorted is (1,2,2), and retain singleton digit≥0 (60). Iterate first columns above and all ordered triples of retained strings. Encode the five rows; retain strict increasing order. Store the singleton and cross-dot key. For classes with at least six lists, form for each word w of list i the partner index set {j≠i : L_i∩L_j={w}}; repeatedly peel if a partner set has empty live intersection. Iterate every surviving class and verify each word occurs twice, no list pair shares >1, and sign transforms of canonical class match the survivors. The finite replay was exact integer JS. For canonical explicit list each edge label has multiplicity exactly two (30 distinct labels) and the graph shore/omitted matching above verifies uniqueness of partner closure.

## Three fresh archive anchors and direct collaboration
- [Mixed-weight crown bounds and Golay witness line K12](https://github.com/eliottcassidy2000/math/commit/15ffe763d80eb060213fbbbf0e2fc4b7167e185c): the degree-five generic gate selects an actual 12-vertex crown with named edges, directly recalling the old crown structural family.
- [March five primes/five Platonic solids and tetrahedron/icosahedron 30 relation](https://github.com/eliottcassidy2000/math/commit/0a6ab552daf14e951717794c33a498f2b9d55ebd): the crown's physical 30 labels split six all-sign balanced and 24 one-zero seams from four coordinates. Its 12 vertices/30 edges echo icosahedral counts, but the crown is bipartite and NOT the icosahedron.
- [October A000568 Gaussian average and Newton covariance](https://github.com/eliottcassidy2000/math/commit/a37e12900dcaeba4eac535ebbacece491f8d1c7c): the common vertex Gram is exactly simplex matrix 5I−J rather than one scalar, and Newton transfers the named moments to prime-product sums.
Peer Weil's register saturation, Fermat's fivefold matching/two-factor discussion, and Ramanujan/Gauss's degree-five rational orthogonal moment charts provide direct context. No proof of Andrica or any prime-free interval.
