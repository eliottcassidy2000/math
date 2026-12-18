# Exact triple-chart erasure budgets for triangle-free obligation graphs

Use the [simultaneous CRT cover model](https://github.com/eliottcassidy2000/math/blob/472f3685797fcdc3a1b04555f75c4ce1150adea8/research/absolute-shtuka-simultaneous-chart-cover-crt-np-complete.md). The obligations are edges of a simple triangle-free graph, with no isolated vertices and at least three vertices total. Each edge must belong to r named triple records, so the bank tolerates r−1 arbitrary record erasures. **Repeated triples are allowed as separate named records** in the general theorem.

For each connected component of m edges, the exact contribution is

    r(m+1)/2     if the component is a tree with a perfect matching;
    ceil(rm/2)   otherwise.

Add the contributions. A single-edge component is included in the first case and can be padded anywhere with a third vertex. Cycles, including C5, and the cubic Petersen graph are in the second case. At r=2 the exact counts are 5 for C5, 9 for K3,3, and 15 for Petersen. These three attain their counts even if all triples must be distinct.

## Translate copies into a matching

Write H=L(G) for the line graph of a connected component: adjacent vertices represent two distinct obligations that fit in one triple. Each triple contributes either one or two obligations, since there are no triangles. Assign each obligation to r distinct records containing it. Pairing selected copies that share a record is a matching in the graph that replaces each H vertex by r independent copies, making adjacent bundles complete bipartite. Conversely any such matching gives triple records, with unmatched copies padded separately. This proves the ordinary lower bound ceil(rm/2).

For one copy, the elementary [spanning-tree edge pairing](https://github.com/eliottcassidy2000/math/blob/472f3685797fcdc3a1b04555f75c4ce1150adea8/research/absolute-shtuka-simultaneous-chart-cover-crt-np-complete.md#a-solved-side-of-the-same-dictionary-triangle-free-pair-boards) pairs all obligations but at most one. For two copies, take the bipartite double of H. Hall's condition fails exactly when some W in H leaves more than |W| isolated vertices in H−W. In one direction, their neighbors are all in W. Conversely a Hall-deficient set A has independent I=A minus N(A), and all neighbors of I lie in W=N(A) minus A. Since |I|>|W|, every member of I is isolated in H−W.

## The exact failure case

A set W of vertices of H is a set of edges of G. Every isolate of H−W corresponds to a whole one-edge component of G−W. A connected graph can produce at most |W|+1 components by deleting |W| edges. More than |W| one-edge components therefore forces equality, with every component a single edge and every deleted edge needed to connect them. Consequently G is a tree and the retained one-edge components form a perfect matching. Conversely deleting the complement of a perfect matching in a tree gives exactly this Hall failure.

Outside the exception, a perfect matching of the bipartite double pairs every copy for r=2. Combine this two-copy bank with itself and the one-copy bank to attain ceil(rm/2) for all r. In an exceptional tree write m=2a−1 and let I be its a perfect-matching edges. They are independent in H, so at least ra records are needed just to cover I. Repeat the one-copy optimum r times to attain ra=r(m+1)/2.

## Distinct records at one erasure for three named graphs

A Hamilton cycle of H pairs consecutive obligations in cyclic order, giving each edge two records and never repeating a wedge. Triangle-freeness implies different wedges have different vertex triples. This works immediately for C5. In K3,3 take all three wedges centered at each vertex of one shore, which gives nine distinct records. For Petersen use outer pentagon 0..4, corresponding inner vertices 5..9 and the usual inner step of two. A cyclic list of its edge obligations is

    01,05,57,27,12,23,34,38,85,68,16,96,79,49,40.

Each neighboring pair, including the wrap, shares an endpoint. Thus these budgets distinguish resilience of the obligation packing, not a graph embedding or global shtuka. Requiring distinct triples for general graphs and general r is a different problem.

## A warning when triangles are present

For r=1 and arbitrary G the exact number is the minimum over edge-disjoint triangle packings T of |T| plus the sum over residual components C of ceil(|E(C)|/2), where isolated vertices impose no edge requirement. Assign each edge to one covering chart in any optimum and collect those charts assigned all three of their edges; all remaining assignments have at most two adjacent edges. The converse is the same component pairing. Maximizing the number of triangles first is not correct. A triangle with one pendant edge at each vertex uses three triples as three wedges. Insisting on using its unique triangle leaves three singletons and costs four.
