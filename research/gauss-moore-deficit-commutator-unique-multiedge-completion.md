# Moore graph deficit commutator: unique multiedge completion and the 57 five-edge gap

2026-12-22. Graph-geometric theorem. Extends [Heraclitus's degree cap and one-edge completion](https://github.com/eliottcassidy2000/math/blob/8f84ef1f8e806b7cb9822bc832a99903c23cc1e5/research/heraclitus-moore-near-extremal-girth-five-degree-cap-one-edge-completion.md). For context, [Smith and Montemanni, The missing Moore graph as an optimization problem (2023), §2](https://iris.unimore.it/retrieve/a0c62652-1816-4920-9b6a-6a75ba9bb047/1-s2.0-S2192440623000047-main.pdf) formulate the same maximum-degree deficit search. Their computational results are not used in this proof. No priority claim or existence decision.

**Theorem 1.** Let a simple graph G have n=q²+1 vertices, no triangles or quadrilaterals, maximum degree <=q, and total edge deficit r=nq/2-|E|. If q>2r, G is obtained from a unique labeled Moore graph by deleting exactly r edges. More generally the sufficient hypotheses are that q exceeds the number k of deficient vertices, and every deficient vertex has a private full-degree neighbor (adjacent to no other deficient vertex). In particular if q>2r(r+1) the degree cap from Heraclitus supplies the hypotheses without assuming the maximum degree.

**Theorem 2.** For q=57 and r=5, the degree cap still holds. Hence any girth-five graph on 3250 vertices with 92620 through 92625 edges has a unique Moore completion (for 92625, already Moore). If Moore-57 does not exist the maximum is at most 92619. In the [codimension-two Clifford support oracle](https://github.com/eliottcassidy2000/math/blob/5fbfd6bf4f19a3cae3236107bca827daef5e4412/research/kaczynski-clifford-chiral-fibers-fixed-support-moore-graph-mondrian.md) that raises the conditional noiseless read lower bound to 5,187,006. Under a maximum degree 57 assumption, even deficits through 28 complete uniquely; no such assumption is warranted for larger unrestricted deficits.

## 1. Exact defect commutator

Write delta_v=q-deg(v), D=diag(delta), A the adjacency matrix, J all ones, and H the symmetric 0/1 matrix indicating distinct pairs of graph distance >2 (infinite allowed). Girth at least five makes the following an exact integer identity:
```
A²+A = J+(q-1)I-D-H.
[A,H]_{ij}=(delta_j-delta_i)(1-A_ij).
```
The second follows by commuting the first with A, since [A,J]_{ij}=delta_j-delta_i. Row sums of H are q delta_v + sum_{u neighbor v} delta_u. These are not a spectral approximation.

Assume all delta>=0. Let L0 be the k low vertices, S their union of closed neighborhoods, F0 the full vertices. Every H row outside S vanishes. **There is no missing full-full pair.** For a full vertex y its neighbors intersect each closed low neighborhood in at most one vertex (triangle or four-cycle would otherwise occur); hence at most k of y's q neighbors lie in S. Pick z outside S adjacent y. If another full x had H_xy=1, then (HA)_xz>=1 but (AH)_xz=0 since the H column z vanishes. This contradicts the zero commutator on full-full coordinates. This eliminates an entire type of overlap, rather than guessing which low deficits pair.

## 2. Reconstruct every missing edge from private neighbors

Block the matrices by L0,F0:
```
A = [L  B; B^T  F],    H = [M  C; C^T  0].
```
B consists of low-full adjacency columns, C of low-full missing-pair columns. For any low u, at most k-1 of its neighbors are low or shared with another low: each other low supplies its own adjacency or at most one common neighbor, never both. Therefore if q>2r, deg(u)-(k-1)=q-delta_u-k+1 >= q-2r >0, since delta_u+k-1<=sum delta=2r. Choose one private full neighbor x_u per low u, so B[:,x_u]=e_u. In particular B has full row rank.

Define R by column u = C[:,x_u]. The full-full commutator says B^T C=C^T B. Its private-private restriction makes R symmetric; its private-arbitrary restriction yields C=RB for every full column. In particular x_u has H-degree delta_u, so every column/row u of R has sum delta_u. R is a symmetric 0/1 matrix with zero diagonal: x_u and u are adjacent. If L_uv=1 then x_u is at distance <=2 of v, so R_uv=0. Thus R is exactly the adjacency matrix of a legal candidate set of new edges, disjoint from existing edges and paying all integer degree deficits. It is independent of the choice of the private chart.

## 3. The low-low overlap is forced by the same commutator

Let D_L have the low deficits on its diagonal. The full-low part of the original identity gives
```
F B^T = J_FL - B^T(R+L+I).
```
The full-low block of the commutator equals J_FL D_L-B^T D_L, i.e.
```
B^T M + F B^T R - B^T R L = J_FL D_L - B^T D_L.
```
Since R1=delta, J_FL R=J_FL D_L. Substitute and cancel; B^T has trivial kernel, so
```
M = R + LR + RL + R² - D_L.
```
This proves exactly the missing overlap relation, with no assumption of independent additions. Let A'=A+diag(R,0). Expansion blockwise gives A'²+A'=J+(q-1)I. All degrees are q and every distinct pair has exactly one path of length one or two. Thus A' is a Moore adjacency matrix and exactly r new edges were added. Any completion uses low-low additions only; its full-low missing-pair correction at x_u is its low adjacency column u. These columns are fixed by C, proving uniqueness.

As a result for labeled Moore count M_q, the number of such deficit-r graphs (in the guaranteed range) is exactly M_q binom(nq/2,r), including disconnected cases if they occurred. This follows by unique recovery and arbitrary deletion, no claims about unlabeled multiplicities.

## 4. A five-edge degree cap for q=57

Here no maximum-degree assumption. Use Heraclitus's same weighted pair-overlap proof, retaining the otherwise discarded slack. Put P=sum positive delta, Q=sum negative magnitude, h=#high, and a=max excess. Then P-Q=10, sum delta²<=1140. If 1<=h<=10, a high vertex needs P>=57a but P<=10a+10, impossible. Otherwise choose any 11 high vertices. A low vertex of deficit b has t incidences with the chosen highs. As in the degree-cap proof,
```
57 sum_selected excess <= sum_low tb
<= 2qr+r + binom(11,2) - sum_low ((b-t)(b-t+1)/2)
=630 - sum_low ((b-t)(b-t+1)/2).
```
Indeed sum binom(t,2)<=binom(11,2) by no four-cycles, and (t-1)b-b(b-1)/2=binom(t,2)-(b-t)(b-t+1)/2. The bound on P from the degree-square inequality gives the rest, dropping only nonnegative high-excess terms. Each selected excess is >=1, so any excess >=2 would cost >=684>630. Every high therefore has excess one. The retained nonnegative integer sum is <=630-627=3 for every selection.

Now P=h+10>=57, so h>=47. Apply the same pair-overlap bound to all h highs (without needing any slack):
```
57h <= 575 + binom(h,2).
```
For integer h in [47,103] this fails (evaluate endpoints of the convex quadratic h²-115h+1150, both negative). Hence h>=104. If any low had b>=3, its degree is at most 54; choose 11 high vertices not adjacent to it, and its term b(b+1)/2>=6 violates the budget 3. Thus all low deficits are 1 or 2, and their number ell>= (h+10)/2.

Let d_u count high neighbors of a low vertex u. Again no two highs may share two lows, giving sum binom(d_u,2)<=binom(h,2). Convexity implies average d <=1+sqrt(2h) since ell>=h/2. Four lows of smallest such degrees have union of their high neighborhoods of size <=4+4sqrt(2h). For h>=104 this is strictly less than h-11 (at 104: <62 versus 93, and the gap increases). Hence select 11 highs outside all four neighborhoods. Each of the four lows contributes at least 1 to the slack budget, contradiction. There are no high vertices.

Now theorem 1 applies since 57>10. This extends the unconditional completion regime through five missing edges, not just through the four already covered by the degree cap.

## 5. Exact replay on known Moore graphs

Constructed Hoffman-Singleton on two shores P(i,j),Q(k,l) in F5²: P rows are pentagons by j->j+1; Q rows pentagrams by l->l+2; cross adjacency l=j+ik. Verified all 1225 distinct pairs have exactly one length-one-or-two path. Reconstructed deleted edges using the private-column rule without using the deletion list: all 175 single deletions, all 15,225 double deletions, and 2,000 deterministically sampled triple deletions passed (17,400 total). No hypothetical degree-57 graph was used. The integer proof, not extrapolation of the 50-site controls, supplies the conclusion.

## 6. Three archive splices

- [Marked endpoint insertion rectangle defects](https://github.com/eliottcassidy2000/math/commit/1bd2b1a241e0965648fdff9cdfa83262cdef5bac): a full mixed block can carry constraints invisible to its marginals; here commuting keeps the entire mixed H block, then forces the low-low block.
- [Direction gluing via a saturated smaller Gram matrix](https://github.com/eliottcassidy2000/math/commit/5242998f09b40789dd0d88b641130055dd107bd1): recover the large gluing object through a full-rank small marked section; the private neighbors give literal identity columns rather than an approximate inverse.
- [November ternary port-chain transfer](https://github.com/eliottcassidy2000/math/commit/b60c7cdea800c715bdc05c7634ce98a8eef8b393): keep the named cross-port state to control all composition steps. Here C=RB is the exact transfer and low-low closure pays the quadratic R² term.

The edge-completion statement is conditional only on the existence of the near graph. The degree-57 conjecture and the larger-deficit extremal question remain open.
