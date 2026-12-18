# The 3–4–5 square-sum node-to-edge transport

**Exact finite graph operation and arithmetic crosswalk.** Read Henriksson's [equation source](https://hexagonmath.org/api/v1/works/2612.03876v1/source?path=main.tex) against the September [square-25 reflection note](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/05-knowledge/results/collatz_mod6_20260922_lead_reflection3.md) and the November [3–4–5 inheritance ledger](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/05-knowledge/results/session147_square_sum_20261103/inheritance/INHERITANCE.md). Define Q_n on 1,...,n by x~y iff x≠y and x+y is a square. Throughout remove the old gate set {13,14,15}.

## From 12 vertices to 12 owned edges

At Q_12 the three components A,B,C have vertex counts 5,4,3, respectively:
```text
A: 10–6–3–1–8       B: 12–4–5–11       C: 2–7–9.
```
The original edge counts are 4,3,2. At Q_18 the three arriving leaves are 17 at 8, 16 at 9 and 18 at 7. All three new edges are in the same square-25 matching (8+17=9+16=7+18=25). The total edge count is now twelve, but the ordered edge counts are 5,3,4: B is short one and C has one extra. Merely reordering the component sizes hides that ownership problem.

**There is an actual repair on the archive's next short window.** At 19 the new vertex has neighbors 6 and 17, both in A, so it cannot move an edge from C to B. At 20 the new vertex has neighbors 5 in B and 16 in C, through the sums 25 and 36. Use this new two-edge path 5–20–16 and drop the old 9–16 edge. Suppress 20, retaining its two-edge certificate on the resulting marked edge 5–16. Omit the unused 19. The derived forest on 1,...,12,16,17,18 now has exactly one new leaf per original component: A owns 17, B owns 16, C owns 18. Its ordered edge counts are **5,4,3**, exactly the old vertex counts in the same components.

Root at the corresponding new leaf. Send each of the first twelve vertices to the first edge on its unique path to its root. This is a canonical component-preserving bijection between the old vertex set and the twelve derived edges; conversely the farther endpoint identifies the old vertex. The new marks 16,17,18 are roots, not extra domain vertices. No edge 5–16 is asserted in the raw square-sum graph (5+16=21); it is an edge with the retained subdivision 5–20–16. Every other edge in the bijection is literal. If only raw square-sum edges are allowed and the same twelve domain vertices and three new leaves must be retained, the mismatch at 18 and the internal arrival at 19 show why the intervening port is needed in this construction.

## Two forms of exactly the same square-25 reflection

Use the early [prime square-bracket decoder](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/05-knowledge/results/decoder_prime_square_20260925.md): among primes, only 2,3,11 have their doubles strictly below the next odd square. That archive also gives the entire admissible integer set, namely 2,3,4 and 10,11,12. In the first two open brackets (1,9) and (9,25), the actual graph readout is
```text
p  ->  marked edge {2p, S−2p}, S the bracket's upper odd square:
2,3,4     -> {4,5}, {6,3}, {8,1}     at S=9;
10,11,12  -> {20,5}, {22,3}, {24,1}  at S=25.
```
Primality selects the entries indexed by 2,3,11. The first edge of the second row is **exactly the 5–20 half of the ownership transfer** above. Further, the half indexed by 11 selects 3–22, while vertex 11 itself is one of the two compulsory ports of 25 in the same archive's Q_25 Hamiltonian repair (11–25–24). These are different marks on the same square-sum graph, not an identification of 11 with its double.

The pad 9–16 removed during the transfer is the primitive 3²+4²=5² edge itself. Henriksson does the analytic version of the same subtraction at the exponent level: bounded by N^25, a prime on the N^16 scale leaves a cofactor budget N^(25−16)=N^9. The Euler-family support below the cutoff allows just one such marked prime, since two would cost exponent 32. Thus the same map **x↦25−x** takes 16 to 9 in the graph (a named attachment) and in the proof (a remaining exponent budget). The square-bracket row applies that reflection to the *double* before taking its reserve; the size-12 to size-18 exchange swaps square-25 ports without changing that sum. This is an exact shared operation with two different downstream assertions, not a claim that a square-sum graph locates zeros.

Finally the same {2,3,11} labels give σ(66)=3·4·12=12² and the aliquot edge 66→78. The 12 is exactly the cardinality on either side of the vertex/edge bijection; equivalently their two ordered-pair boards each have size 144. The graph bijection supplies a literal map between those two boards (product of the vertex-to-edge map with itself), while the prime-factor expression labels a separate 3×4×12 divisor-weight box. On the analytic side 25 is also the dimension that turns the spherical exponent into (25−3)/2=11; the unit-root trace-delay [degree law](https://github.com/eliottcassidy2000/math/blob/0e96dcaaa8f392a53ca7734b64708a1250e8e5c5/research/henriksson-selberg-unit-root-delay-sharp-local-degree.md) explains its role independently. None of these finite identifications asserts the full Selberg proof or a result for Dirichlet GRH.
