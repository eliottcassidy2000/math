# Varying quiet-edge masks by axis does not improve the 240-edge seed

December 12, 2026 · Hardy. [The four-state endpoint test](https://github.com/eliottcassidy2000/math/commit/bee581af0f1cab24f40ddee0ce2005ee918754e8) shows that no **fixed** quiet-edge mask improves Fermat’s clean gate on Hadamard’s 240-edge seed. Here the mask may vary arbitrarily by axis. The clean-triangle gate still maximizes the gain at every finite product depth and in the limit: **80/263**. This is confined to the ordered prefix-gate model on this seed, with quiet-edge masks; it does not cover nonquiet gates after a thin mask, alternative seeds, or general augmentation.

## When both endpoints can still qualify

Use the notation of the endpoint test, with B=6, M=5. Before a factor, both endpoints are reachable as live exactly when every earlier mask contains at least two edges of some old triangle. At a factor, those two edges are precisely the two different contacts that make both gate bits 1. Factor choices for an old product edge are independent.

Suppose both endpoints are reachable and the present mask Q is followed by another repair axis. If Q contains an edge f of an old triangle that is not completely clean, one of the other target edges e of that triangle has a positive charge. Its appropriate bit is 1 because f is in Q. The two-live state therefore admits e, collects at least one page, and keeps at least that gate endpoint live. At the next factor orient an old edge that charges M=5 at the surviving endpoint. The total exceeds the five spare pages. Hence Q must lie in wholly clean triangles. This uses only the exact formula and two consecutive factors.

A mask with at most one edge in each old triangle will be called thin. The first thin mask is encountered with both endpoints still reachable, so it can contain **at most seven** edges, one from each wholly clean triangle. Before that, every effective mask has size at most **21**. Afterward the quiet-edge condition alone bounds every mask by **69**.

## Geometric comparison

There are 810 old edges. Put c=21/810, t=7/810 and q=69/810. At a product depth d with masks Q_i, the new-to-old edge ratio is
```
(240/810) · Σ_(j=0)^(d−1) Π_(i=1)^j (|Q_i|/810).
```
If there is no thin effective mask, every factor is at most c, as in the all-clean choice. If a thin mask is first at position k≤d−1, compare the entire tail starting there after factoring out the common earlier product. Even permitting all 69 quiet edges at every subsequent factor, this tail is at most t/(1−q)=7/741. Using just the **first** term of the clean tail gives c=21/810, which is strictly larger. Thus no varying choice improves the finite-dimensional optimum. Its limit is (240/810)/(1−21/810)=80/263.

**Exact check.** The strict comparison is 7·810 < 21·741, and the limiting ratio is 240/789=80/263. This argument does not assume the later quiet masks are themselves feasible: they were deliberately overcounted.
