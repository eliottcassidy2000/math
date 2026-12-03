# Paired source–sink deletion and ears in the 3,307-vertex host

An open ear is a path whose endpoints are already present and whose internal vertices are new. A global source has no incoming arc; a global sink has no outgoing arc. For distinct terminals $s,t$ and a nonempty remaining oriented graph $D$, let $H_{uv}(D)$ count its directed Hamilton paths starting at $u$ and ending at $v$. Restoring the two terminals on their allowed contacts gives the exact count
$$
               H=\sum_{s\to u,\ v\to t} H_{uv}(D).
$$
A spanning path must shed its first and last sites simultaneously. Consequently unrestricted universal terminals preserve the count. Restricted ports select particular matrix entries. For an interior region the same identity applies to a single visit if its external attachments enforce that visit. A native branch of this host requires at least 55 visits in a spanning path.

## The full host exists unconditionally

| Operation | Result |
|---|---|
| Delete one ordinary branch and one label from the other branches | $U_d$ becomes an induced $U_{d-1}$ after exactly $d$ pairs. A pentagon and 1,651 three-edge ears span $U_{57}$. |
| Make each matched ear's two interior sites the successive source and sink | The full shell has zero spanning paths. Two adjacent pairs would require two distinct connecting edges at the exceptional pair; only one of the neighboring pair's sites can supply such edges. |
| Pair the ends of two equal-length paths through the same shell | Every one of 1,647 successive paired deletions from 3,307 to 13 sites can preserve the exact chosen count. On the 13-site host, suitable ordinary-leaf terminals give 0, 1, 2, 3, 4 or 6. |
| Delete an arbitrary set of sites | Every deletion of at most **55** leaves a Hamilton cycle. Every deletion of at most **54** permits a spanning path between **any two prescribed surviving sites**. Both thresholds are sharp. |
| Make local sources and sinks in intervals of a spanning word | There are 551 disjoint pairs whose independent removal preserves $3^{551}$ directed paths, and a construction with 26 pairs nested around one triangle. Two switchable arcs give $1,7,65537,458759$ on the same host. |

The first three operations preserve the nested host structure or a specified orientation. For arbitrary faults the Hamiltonicity statements concern the surviving undirected support, which can be oriented along its constructed path to realize exactly one. The arithmetic switches use a missing edge of the host and an oriented clique. A tournament obtained by adding the host's missing pairs has a different count. [Parallel ears and paired paths](LAYERS.md) · [Sharp deletion proofs](FAULTS.md) · [Local count products and two-switch construction](RECURSION.md)

## Retaining all edges of a hypothetical degree-57 Moore core

**CONDITIONAL on existence.** Also require the larger subgraph of $U_{57}$ to have girth five. A spare leaf has at most one contact with the core, since any two core vertices are at distance at most two. Hence at most two spare leaves can be internal in a disjoint union of paths: each such leaf must use its spoke to the same spare head. With $k$ paths, at most $2k$ additional spare leaves can be endpoints. The exact maximum coverage is
$$
             \min(3307,3253+2k),\qquad 1\le k\le3307.
$$
One fixed oriented graph attains this for every $k$. Route one ear through the spare head along a core Hamilton cycle. Designate 27 more cycle arcs at which removable sources and sinks can cut that cycle into paths. Turning on any $k$ of the 27 pairs covers $3253+2k$ sites in $k$ paths. All 27 pairs are necessary to cover the whole host. With only one active pair, the Hamilton-path count is exactly the number of directed core Hamilton cycles using two specified arcs. With two active pairs, the observed pairing of starts to ends distinguishes a single core cycle from a two-cycle cover. [Construction, exact transfer and sharp bounds](HOST-EARS.md)

Inside the core itself any prescribed terminals permit an acyclic orientation with unique source and sink and zero spanning paths. Adjacent terminals also allow exactly one. The surviving order and its table of labelled cyclic triples recover the full underlying Moore graph after up to **57 erased sites** without supplying the surviving degrees, up to a permutation of the erased names. This includes an entire missing branch. For two erasures the reconstructed footprints have 56 disjoint contacts apiece for an adjacent pair, or 57 apiece with a single common contact for a nonadjacent pair. The observation uses the [earlier ordered tournament completion](../moore57_oriented_supergraphs_20261202/RECONSTRUCTION.md), so the directions assigned in an independent orientation are additional data. [Core ears and reconstruction](CORE.md)

The host recursion changes the number of branches and labels. Inside a selected Moore core, the adjacent-terminal grid gives a different recursion: its state records a row and a label, and its input selects the next row. After reconstructing a deleted branch, fixing the grid coordinates restores the corresponding row-to-row permutations. Completing a new board still requires the one- and two-step uniqueness constraints. [Ternary transport criterion](../moore_recursive_ternary_rule_20261203/README.md)

## Reproduction

Run the following programs in this directory. The host constructions at size 3,307 use explicit host labels. The degree-57 Moore results use structural proofs, with controls on the actual Petersen and Hoffman–Singleton graphs or the synthetic matchings identified in each note.

```sh
python3 -B layers.py
python3 -B fault_check.py
python3 -B recursive_check.py
python3 -B host_ears_check.py
python3 -B core_check.py
```
