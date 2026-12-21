# From the degree-two 27-clock to the cubic Petersen 125-clock: 21 repaired charts

This continues the [Collatz C27 marked cycle](../05-knowledge/results/ramanujan_collatz27_moore_cycle_and_elliptic_3_torsion_dictionary_20261212.md), [125 affine panel](./shannon-27-125-cubic-affine-panel-universal-smith-law.md), and the older [Petersen half-trace bridge](../05-knowledge/results/half_trace_moore_comparison_projector_20261209/README.md). It is an explicit graph construction, rather than an inference that the degree-two and degree-three Moore problems are equivalent.

An odd cycle C_(p^d) has two signed steps and is a degree-two Moore graph in its own diameter. Reducing labels modulo p gives a marked p^(d−1)-sheet cover of C_p. To make degree three, use two copies of the cycle on Z/n and give one shore step 1 and the other step k, connecting corresponding indices by a spoke. This is the standard generalized Petersen graph G(n,k). The n=5,k=2 quotient is exactly Petersen, the cubic diameter-two Moore graph; the n=3 quotient is a triangular prism instead, and has triangles. The following full marked-lift census is elementary.

**Theorem.** For n=5^d with d≥2, put k≡2 mod5, 0≤k<n. Every G(n,k) is a connected n/5-sheet cover of Petersen. Among the n/5 possible marked step choices:
- exactly two have girth 5: k=2 or k=−1/2 mod n;
- exactly two have girth 6: k=−3 or k=1/3 mod n;
- all the remaining n/5−4 have girth 8.
No girth 7 is possible in this marked family. At n=125 this is precisely 2+2+21. It does not make these 250-vertex graphs diameter-two Moore graphs.

## Proof of girth classification

The outer and inner cycles have length n since k is a unit. Any simple cycle with fewer than eight edges that uses spokes must use exactly two: an even number is necessary to return to the initial shore, and four distinct spokes require at least four horizontal edges to separate them. A two-spoke cycle consists of a nonempty simple path along each shore, each going in one direction along its cycle. Thus, for total length <8, it has positive lengths a,b with a+b≤5 and satisfies a±bk=0 mod n. Conversely every such relation constructs a simple two-spoke cycle of length a+b+2. Reduction modulo5 with k=2 excludes a+b=2, and a+b=3 has exactly the two possible equations k=2 and k=−1/2. For a+b=4 the possibilities are k=−3 and k=1/3; these four residue solutions modulo n are distinct for n≥25. For a+b=5 there are no solutions modulo5 (test (1,4),(2,3),(3,2),(4,1) with either sign). Finally for every k in this family, the commutation square of the two horizontal steps, joined alternately by spokes, is a simple eight-cycle: (0,outer)→(1,outer)→(1,inner)→(1+k,inner)→(1+k,outer)→(k,outer)→(k,inner)→(0,inner)→(0,outer). The four labels are distinct because k is not 0,1,−1.

## The marked converse pairing

Exchange the shores and relabel i↦k^{-1}i. This maps G(n,k) to G(n,k^{-1}); reversing the inner step orientation allows −k^{-1}, landing back in k≡2 mod5. Thus the n/5 marked charts carry an involution k↦−k^{-1}, with exactly one fixed chart at each depth: solve k²=−1, and the root 2 mod5 lifts uniquely by the unit derivative 2k. At n=125 it is k=57 (57²≡−1). The 25 charts therefore split exactly into one self-dual and twelve paired charts, with the girth-five and girth-six exceptional pairs each exchanging within themselves; the 21 girth-eight charts are one self-dual and ten paired. This is a statement about the marked exchange, not an assertion that no further unmarked isomorphisms exist. For the ternary modulus 27 there is no solution of k²=−1 even mod3, so no such self-dual step pairing on its unit cycle.

This exhibits why the prime 5 is privileged for the degree-three local Moore quotient: two full five-cycles and a matching produce the ten-vertex graph whose switch k=2 exchanges the outer and pentagram shores. The three-axis 27 clock instead naturally supplies its degree-two ternary quotient sequence. The finite 125-lift atlas has 21 genuine short-cycle-repaired charts and two exceptional pairs. The numerical echo of Chan–Pak's 7 and21 cannot prove that Hamiltonian path count conjecture, and nothing here excludes a sixth Fermat prime.
