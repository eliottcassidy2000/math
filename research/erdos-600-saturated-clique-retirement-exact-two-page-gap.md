# Erdős #600: retirement blocks eliminate the degree-ratio and K4 restrictions in the exact-two-page sector

2026-12-22. Let F_b(n) maximize edges subject to every edge having between 1 and b common neighbors. The requested adjacent threshold gap in [Erdős #600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean) is F_(b+1)(n)-F_b(n). Extends [Heraclitus's paired clean-safe same-order retirement](https://github.com/eliottcassidy2000/math/blob/2095993ef48ec0db443648ad83914d9493a92cc0/research/heraclitus-erdos600-clean-safe-paired-same-order-retirement.md). A whole saturated clique can pay for separate donor singletons. This closes all exact-two-page hosts, including K4-rich and arbitrarily irregular ones, and the entire minimum-three-pages sector for every fixed cap b>=3. It does NOT show these sectors contain all extremizers.

## 1. General retirement-block switching

Let H be G with additional conflict edges joining two vertices when both are pages of the same old edge. As in Heraclitus, D=max degree H <= (1+b(b-1)/2)Delta, with Delta=max degree G. A retirement block R is admissible if deleting all its vertices leaves every surviving old edge with at least one page. Suppose M admissible q-vertex blocks R_i are pairwise disjoint with no H-adjacency across blocks, and each spans at least a edges.

Write M=(q+1)h+remainder, h=floor(M/(q+1)). Retire all vertices of the h blocks of smallest total degree. In each of qh other blocks, clone just one maximum-degree vertex into independent twins. All remaining vertices have multiplicity1. The n-vertex order is preserved: qh copies are added and qh vertices are deleted.

Each old surviving edge has at most one marked donor page because the donor marks come from distinct H-separated blocks. All retired pages of any particular old edge are in a single retirement block because different blocks are H-separated. By admissibility they cannot exhaust the pages of a surviving edge. Thus every copy edge has between1 and b+1 pages; no surviving-edge cascade. With epsilon=w-1, exact edge gain is
```
sum_v deg(v) epsilon_v + sum_uv in E epsilon_u epsilon_v.
```
The linear part is >=0: the maximum degree in each donor block is at least its mean, and every donor block has mean >= every retirement block's mean. The quadratic part comes only from within retirement blocks, all signs negative there, so gain >= ah. A donor block is NOT itself doubled. This is why K4 page conflicts inside a donor block no longer matter.

## 2. Three sources of admissible blocks

Assume every edge in G has at least two pages (hence all vertices safe).
- Any clean edge, meaning not in a K4, is an admissible q=2 block: no surviving edge has both endpoints as pages, since that would form a K4.
- Any saturated clique K_(b+2) is an admissible q=b+2 block. If a surviving edge xy lost all its pages to the clique, pick two such pages u,v. The endpoints x,y are both common neighbors of uv. But the b other clique vertices exhaust the cap b pages of uv, so x,y lie in the deleted clique, contradiction. Every clique edge determines this entire clique uniquely, so these cliques are edge-disjoint. This also shows a vertex belongs to <=Delta/(q-1) such blocks.
- If every edge has at least THREE pages, every q=2 edge is admissible regardless of K4 membership: deleting two vertices cannot remove three pages.

For m_C edges in saturated K_q cliques (q=b+2), greedy H-separated selection yields M>=ceil(2m_C/[q^2(D+1)Delta]). Indeed there are m_C/binom(q,2) cliques and each chosen q-vertex clique forbids at most q(D+1) sites, each belonging to at most Delta/(q-1) blocks. For m_E eligible q2 edges, similarly M>=ceil(m_E/[2(D+1)Delta]). Apply Section1 to these two families separately. The gain scales at least a positive constant depending only on b times m_C/Delta² or m_E/Delta², up to an additive constant.

## 3. Exact-two-page case b=2

Every edge is clean or belongs to a unique saturated K4. Set m=m_E+m_C, Delta>0, G=F_3(n)-m (nonnegative). We have
```
G >= m_E/[6(D+1)Delta]-1
G >= 3m_C/[20(D+1)Delta]-6
G+6 >= m/[16(D+1)Delta] >= m/(48 Delta^2).
```
The third line follows because max(m_E/6,3m_C/20)>=m/16; D<=2Delta. The floors in Section1 give the first two inequalities.

Crucially NO bounded degree ratio is required. A one-donor, one-retired-vertex operation on a maximum- and minimum-degree vertex is always admissible when every edge has at least two pages. This pays at most one extra page and removes at most one. Its exact edge gain is Delta-delta-1[donor adjacent victim] >=Delta-delta-1. When all degrees agree the inequality is trivial. Hence G>=Delta-delta-1. With average degree dbar=2m/n, we have Delta<=dbar+G+1. Put B=G+6. Then
```
B >= m/[48(dbar+B)^2].
```
If B<=dbar, B>=n²/(768m); if B>=dbar, B>= (m/192)^(1/3). Thus the explicit inequality
```
F_3(n)-m + 6 >= min(n²/(768m), (m/192)^(1/3)).
```
As m tends to infinity and m=o(n²), both quantities tend to infinity. Fixed-cap sparsity m=o(n²) is the Ruzsa–Szemerédi result recorded in the formal #600 source. Therefore EVERY sequence of exact-two-page graphs with m→∞ gains an unbounded number of edges at the same n in cap3 (if m stays bounded then the extremal gap already grows by taking disjoint triangles). If a sequence of cap2 extremizers is exact-two-page, the requested adjacent gap diverges along it. This eliminates the earlier near-regular and clean restrictions together. No claim about extremizers with one-page edges.

For any b>=3 and hosts all of whose edge books have at least three pages, Section2 yields the same argument with a positive b-dependent constant. More generally minimum-two-page hosts with a positive edge fraction clean or in saturated cliques give the same asymptotic result. These are conditional sectors of the actual problem, not a modified conjecture.

## 4. Independent switching checks and archives

Checked 200 block-tree graphs obtained by successively gluing K4 or K_(2,2,2) along a single vertex, including mixed K4/clean cases. Every book was exactly two. Across one-vertex switches and two retirement-block types, 466 same-order switches were checked edge-by-edge, 360 strict gains (maximum 35), no book failure. On a disjoint union of 5 K4s, retire one clique and clone one vertex in each of the other four: order20, original30 edges, new36 edges, every surviving edge has 2 or3 pages. The two-donor paired-edge scheme cannot touch this K4-rich example.

- [March adaptive vertex insertion/deletion](https://github.com/eliottcassidy2000/math/commit/e17015115da2f46a7d36c8619f92cfdd768b1d05): named deletion choice affects retained structure; here the donor/retirement roles are asymmetric and actual order is balanced before counting gain.
- [May interleaved staircase paired degree sums](https://github.com/eliottcassidy2000/math/commit/1038f495ca33ed0db1723e4d891c3cbdbbc130fd): retaining an endpoint block's degree sum rather than each degree alone made a recursion tractable. Here ordering block means eliminates any need for regularity, with a separate one-vertex degree-spread bound.
- [July c-averaged ruler retirement recursion](https://github.com/eliottcassidy2000/math/commit/86cf614ba865c4b928c08c840559bf2f90390fe5): the proof discipline is to retire a whole valid unit before a coarse averaging step. Here each saturated clique is such a unit because internal pages exhaust its edge cap; no lonely-runner result is imported.

Next gate: private single pages remain the obstruction. A retirement block containing an unsafe site needs an explicit local replacement or deletion charge, not merely larger degree spread. For b>2, a K4 can be nonsaturated, allowing surviving outer edges to lose both pages. General #600 remains open.
