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

## Stronger result: even nonquiet axis masks cannot improve it

The same conclusion holds if an axis mask is any subset of old edges. It may now create triangles with two inserted edges, so the four-state count is used only as a **lower bound** on old-edge pages: all the triangles it counts have exactly one inserted edge and exist regardless of any other triangles.

Before the first thin mask, all earlier masks offer two eligible legs of an old triangle. Suppose a nonquiet f occurs in the current effective mask, just before another repair axis. Choose a local triangle with f and one inserted edge at the current axis. At the next axis choose a local triangle with an inserted edge on the leg whose earlier contact was f. At each earlier axis choose an old triangle whose two appropriate legs pass that axis's mask; at later axes use old triangles. In the product this gives one triangle with two inserted edges. The earlier inserted edge already has its six original-only pages: exactly six at the insertion axis and the unique old page at all the other axes. The extra page is impossible. Hence until and including the first thin mask, the original quiet-only argument applies.

Afterward, provided no earlier mask is empty, each single endpoint is still reachable: independently at each earlier axis, orient a target old edge whose contact at that endpoint belongs to its mask. A mask edge f=uw with old triangle uvw must satisfy
```
a(u,v)=a(w,v)=0.
```
Otherwise the eligible endpoint charges now, continues, and contributes five more pages at the next axis. If a mask is empty, all later gains are zero, so it cannot help.

Call an old edge passing these two tests directionally safe. In a dirty old triangle, at most two edges are directionally safe: if all three passed, all six directional charges would vanish. If two edges uv and uw pass, then the opposite edge vw is quiet, because its two directional charges are among the tested zeros. Thus a dirty triangle containing two safe edges consumes one of the 69−21=48 quiet edges outside clean triangles, which are in disjoint old triangles. There are 270 old triangles, seven clean. The total pool of directionally safe edges is therefore at most
```
21 + (270−7) + (69−21) = 332.
```
Use q=332/810 in the tail comparison. Even this larger upper bound gives t/(1−q)=7/478<21/810. So allowing **arbitrary old-edge masks varying by axis** in this ordered prefix scheme cannot improve the clean gate. Adaptive masks depending on the earlier coordinates, or changing the insertion seed or order rule, are still separate.

[Heraclitus independently obtained the same axis-varying result](https://github.com/eliottcassidy2000/math/commit/839ed3783edc8a1658f356dd2d7e4b2418c50043) with an exact count of 67 directionally safe edges, including 20 nonquiet ones. I replayed the published seed and obtained those exact counts. The 332 bound above is a separate counting argument that avoids enumerating directionally safe edges.
