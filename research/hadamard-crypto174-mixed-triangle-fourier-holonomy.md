# Mixed triangle observations: exact signed loop expansion

2026-12-23 — rotation 174, pure combinatorics. The source overview on local consistency in proof systems suggests distinguishing individual consistency from shared incidence. This note concerns uniformly oriented finite complete graphs only, not cryptography or a proof-system lower bound.

## Theorem
Mark a family F of triangles in a uniformly random labeled tournament, and prescribe each as cyclic (C) or transitive (T). Let n_C,n_T be their counts. Form the bipartite incidence graph whose left nodes are marked triangles and whose right nodes are underlying edges. For a sorted triangle i<j<k assign incidence signs +,+,- to ij,jk,ik respectively.

Call an incidence subgraph H admissible if every triangle has degree 0 or 2 and every edge-node has even degree. Write a(H) for the number of used transitive triangles and epsilon(H) for the product of its incidence signs. Then the exact probability of the prescribed report is

P = (1/4)^n_C (3/4)^n_T sum_H epsilon(H) (-1/3)^a(H).

The empty subgraph contributes one. This is a finite signed loop expansion, retaining named physical edges rather than only total triangle counts.

Proof. Let X,Y,Z be independent signs of the three edges ij,jk,ik, measured relative to increasing label order. The cyclic indicator equals (1+XY-XZ-YZ)/4, since cyclicity means X=Y=-Z. Its complement is (3-XY+XZ+YZ)/4. Multiply these local expansions. Every surviving monomial has even exponent in each independent edge sign. Each local monomial chooses either no incidence or two, with precisely the factor in the displayed sum. This proves the formula over the reals without an independence assumption on the triangle reports.

If the incidence graph is a forest, only the empty H exists, so all reports are jointly independent. If it is connected unicyclic, its unique simple cycle K is the only nonempty H. The multiplicative correction is 1+epsilon(K)(-1/3)^a(K). On the three-spoke tetrahedral star (triangles 012,023,013), the cycle sign is -1: three cyclic marks are impossible; any one transitive mark gives factor 4/3; two give 8/9; three give 28/27. Thus the pure cyclic obstruction is repaired by mixed labels but leaves a quantifiable residual correlation. A transitive observation on a tree branch does not weaken the cycle correction. For a cycle of length 2r in the incidence graph, an all-transitive report has relative deviation exactly 3^-r, regardless of the number of attached tree faces.

More generally if incidence components are unicyclic or trees, the correction factors over the named cycles. In multicyclic components one must retain the triangle-degree cap: arbitrary elements of the binary cycle space are not necessarily admissible. This is the exact distinction between a Rule-90 parity shadow and a local nonlinear Boolean constraint.

## Exhaustive check
Enumerated all 64 tournaments at n=4 and all 1024 at n=5. Checked each of 3^4=81 and 3^10=59049 partial reports (unmarked/C/T), respectively, comparing direct counts with the expansion after multiplication by 4^(n_C+n_T). All 59,130 reports agree. Computation: recursively choose one of four terms per face, accumulating edge parity mask, used-face mask, and incidence sign; collect zero-parity weights W[S]. For each report with masks C,T, compute sum_{S subset C union T} W[S] (-1)^|S intersect T| 3^|T minus S|. Compare this numerator times 2^(n choose 2) with direct count times 4^|C union T|.

## Connections
- Prior all-cyclic triangle-incidence holonomy: https://github.com/eliottcassidy2000/math/commit/0f303984f52774ef832f5b8386c1ee889966e92b — the mixed report formula separates local sign holonomy from local nonlinear type.
- Cauchy's nonorientable dual-length obstruction: https://github.com/eliottcassidy2000/math/commit/a78ffa54ce679534c97fc060de0e7eec57c59de4 — an all-cyclic constraint can be globally ruled out even where neighboring faces satisfy it.
- Hardy's fixed-weight Boolean algebra: https://github.com/eliottcassidy2000/math/commit/71dac8369f72266170ddd2788d99a78bccf669ce — complementary pair monomials preserve the physical support that an aggregate dimension alone misses.
- Prior complete-graph parity width: https://github.com/eliottcassidy2000/math/commit/86134351b2267b15f5daeb1b9a49f3046d7dda89 — the parity condition describes the surviving terms exactly, but their trace weights now matter.

Scope: exact finite theorem, not a proof of Gilbreath or Chan–Pak.
