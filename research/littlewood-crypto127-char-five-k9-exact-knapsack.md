# Characteristic five k=9 cutoff: exact 512 via orbit-weighted swap incidence

Ordered session 168/223; pinned crypto-notes manifest directory 000127 (manifest only). Independent modular incidence theorem after 126 closed k8. **Result:** characteristic5 top-marginal minimum at k9 is exactly512, uniquely the alternating nine-pair cube. We also obtain stronger auxiliary complement bounds that prepare the k10 transition.

## Strengthened symmetry partition test (no kernel vector enumeration)
Let f on d-subsets of v labels have all (d+1)-up-sums zero over F5. Suppose every nonzero swap difference on remaining v-2 labels costs at least L in support, and f has support s<=W. Partition labels into classes under transpositions preserving f; let sizes c_i. If f constant, it is zero unless d+1≡0 mod5; that exceptional constant has full support and is excluded by W in the present cases. For nonconstant f the number of crossing class pairs is D=C(v,2)-Σ C(c_i,2). Each supported d-set of profile a_i has EXACT contribution
J(a)=d(v-d)-Σ a_i(c_i-a_i)
to the available distinct-class comparisons. Each crossing pair's nonzero swap-difference contributes at least L; thus LD<=Σ_supported J(a). A profile orbit has weight w(a)=∏ C(c_i,a_i), and must be wholly included or excluded.

Obtain a rigorous fractional-knapsack upper bound: among profiles with Σa_i=d and w<=W, sort by J decreasing and fill W slots (allow fractional/partial orbits). If this total <LD, discard that partition. Initially only D<=floor(W*d*(v-d)/L) need be checked. The relaxation overestimates the true available incidence, hence exclusions are exact. Extension fields reduce to F5 by projection as in 126 (indeed the inequality itself needs no finite field cardinality).

## Exact finite replay
The additive d5 kernel bounds on v13,14,15 are respectively495,715,1001, by the multiplicity DP of 125 (2375,3055,3871 nonconstant F5 multiplicity lists; only the one-exceptional-value patterns minimize). Use the previously proved 210 at v11,330 at v12. Sequentially apply the above test:
(v,d; L,W; candidate partitions; survivors)
13,6;210,329;65;0
14,6;330,494;64;0
15,7;330,494;87;0
15,6;495,714;61;0
16,7;495,714;86;0
17,8;495,714;109;0.
In each row L is the earlier lower bound for the swap difference on (v-2,d-1), so induction is rigorous. Thus all three last kernels have support>=715; the first three have >=330,495,495. These are sharp: the indicator of all d-subsets containing a fixed (d-4)-subset has up-sum zero, since each (d+1)-set containing that fixed set has exactly5 such d-facets, and its support is C(v-d+4,4).

Reproduction: list all descending integer partitions of v, reject one-class or LD>W*d*(v-d); list bounded profiles a; accumulate available w by integer J; greedily take min(w,remaining W) in descending J; compare sum to LD. No exhaustive field coefficient search, only these small integer counts.

## Apply at k9
Every active link has support>=256 from 126. For s<=512 this forces v<=18. If v<18, complement to d<=8; d<4 zero, d4 constant clique cost715, d5 at v14 additive min715, and the three last census rows give min715 for d6,7,8. So v=18 and s=512, every link a minimum cube. The same skeleton missing-partner argument as 125 gives the unique alternating nine-pair support and weights.

Three roots: named Ferrers orbit capacity versus raw count, exact characteristic-three triangular staircase, and peer's convex entropy inequality for relative-offset fibers. The new knapsack uses the actual possible whole orbits and named swap incidence, proving 512 without a massive linear-code search. The next transition k10 is where the complete-block upper bound1001 first wins over2^k; equality requires separate classification.
