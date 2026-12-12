# Bounded-window exterior automata still cannot split Darby's actual graph

2026-12-12. Fuse the [split-box endpoint construction](https://github.com/eliottcassidy2000/math/commit/9ed9c8c15367322ae7385a75d92870682f53a202), the [cofinal monoid saturation](https://github.com/eliottcassidy2000/math/blob/1a2fcb53a5d7c826d0ff9cabf1df250879621662/05-knowledge/results/riemann_erdos592_darby_commutative_monoids_exact_interiors_20261212.md), and the [shape-dependent caps](https://github.com/eliottcassidy2000/math/commit/2e07709ebc5f72ac16c284aaea114593149cc674).

**Reader obstruction on Γ₁.** For each of the six exterior marked runs allow all of these simultaneously:
- its first and last m marks;
- occurrence counts of every contiguous factor or scattered subword of length at most m, each capped at any prescribed finite integer;
- a fixed finite-group fingerprint, or a finite commutative-monoid fingerprint.

The three interior runs may be read with their **exact numeric labels and marks**. The finite bounds m and the caps may be arbitrary functions of the interior *marked shape*, with no global bound. No finite palette of this combined observation avoids monochromatic triangles. The local pattern readers are genuinely sensitive to the order of marks; for example bt and tb do not have the same contiguous counts.

## Keep both ends, then saturate the middle

Choose the finite shift graph on 2^b+1 labels for a b-color palette, dilated by a common multiple so all positive flanks in that family are longer than the largest needed m. Since only finitely many shapes enter, use one common maximum m and cap C. Work over coordinates above m+2.

Use the seven-C-batch lift with the two pauses in C. Its first/last symbols from the cited construction can be thickened to identical whole windows on all three edges as follows. At a fresh block start t use at least m ordinary positions before the next mark; at a top selector b follow with that same fresh start t. At a resumption u keep at least m ordinary positions before the next mark. At a complete block end b reserve at least m ordinary positions just before it, and at a pause u reserve at least m ordinary positions on both sides of the interleaving cut. A and B use the same ordinary guards on either side of their exact itineraries. The flanks that merge into exterior runs in another projection have length at least m, so they do not change these windows. Consequently every exterior prefix is the corresponding m-letter prefix of btu^m, tu^m or u^m according to its initial mark; every suffix is the corresponding suffix of u^m b or u^m. Matching the end types thus matches their full windows.

Program wildcard contents as in the split-box proof, reserving the first complete block before the compensating program if necessary and a complete end block after it if necessary. Where a batch is partial, keep its controlled opening or closure on the appropriate side of the compensating program. Every exterior run contains at least one wildcard batch with room for complete spare blocks. This is the same placement that lets the six group fingerprints be made equal.

Every legal endpoint word starts with its top box, followed by full blocks of the form
```
t u^h1 t u^h2 … t u^hs b
```
with all ordinary gaps at least m. The initial bt is identical to a boundary between two complete blocks. An exterior run is a contiguous substring of this endpoint word even when the other vertex interrupts the global order. Therefore every contiguous factor of length at most m that can occur in an exterior run already occurs in two consecutive full blocks with at least two segments in each and ordinary gaps at least m. Indeed the only short nonordinary patterns are a single t, a single b, or the adjacent pair bt; successive such clusters are separated by at least m ordinary letters. Include sufficiently many such pairs of complete blocks in each wildcard batch to saturate every possible contiguous-factor cap. Every scattered word of length at most m over the three marks occurs in m complete blocks (one chosen mark per block). Include at least C disjoint such copies so it also reaches its cap. No new forbidden contiguous factor is created at a join, since all padding is actual ordinal text with the same long gaps.

These universal programs can be made neutral in the projected group by including their inverse as a further complete-block program. Add the commutative collapse block if needed. Specify all these complete-block counts before choosing the top selectors; reserve the prefix/suffix guards outside the added programs. All block openings and segments can be arbitrarily large with the requisite congruences. This leaves exactly the common finite fingerprints of the original construction, as well as the matching endpoint windows and saturated pattern counts.

## Exact interiors and the limit of the result

With the exterior summaries fixed, apply finite-arity Ramsey for the finitely many interior shapes on the infinite arithmetic progression allowed for interior labels. The exact interior selectors used there can have the required residue, as in the prior exact-label construction. The shift graph then forces an adjacent pair of types of the same color, and the padded ordinal triangle realizes it. This rules out these local and subsequence observers, not arbitrary transition monoids.

There is a concrete reason not to let the caps depend on the exact numeric labels without further work. A cap equal to the last interior label already sees the **exact lengths of the four exterior runs preceding the last interior run**: every coordinate in them is smaller than that label. Saturation cannot make those four lengths invisible to this reader. The two trailing exterior runs may still be arbitrarily long. Exact exterior lengths, and the unrestricted edge-coloring test for #592, remain separate.
