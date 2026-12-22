# Erdős 151: the square-free partial boundary constant drops to 61/3

2026-12-22. Refine the [open Petersen partial-collar proof](https://github.com/eliottcassidy2000/math/commit/d3d0e471f2e1d76a52e8d32450bfbd9a8747f0ae) using Weil's first-missing-name flux observation. The square-free and degree-nine physical reduction hypotheses remain in force. Let J=E_1 be edges of the triangular-module graph H with both endpoint modules cubic, m=|J|, q the number of edges joining a cubic to a noncubic module, B the noncubic modules, P=sum_(v in B)(3-deg v). Then

    m <=14q,     3|V(H)| <=61P.

This improves the radius-three bound 77P/3. The key is that the open Petersen test does NOT require the two final boundary modules to be cubic.

## 1. E_2 already suffices to veto saturation
Consider a fully saturated extra-center pair i,x in J with i in E_2. Its four possible endpoint-slot paths form the K4 cross-subdivision of the original square-free argument. Each intermediate module is adjacent to an endpoint of i and so is cubic (distance at least one from B). The diagonal-attachment argument therefore runs: the third edge w at each intermediate module is an actual pinch to another module. Its matching exists because an actual edge of H joins two modules, even if the far module has a private corner. Starting from x along its prescribed opposite matching and then the actual matching at w still forces the low-pair alternative at x, whose four named low labels are exact because x belongs to J. Thus the two opposite attachment pairs coalesce to the two modules R,S as before.

R and S may now be **noncubic**. Each has two named internal edges, so the third corner is either a further pinch or a private corner. This is exactly the uncertainty the open Petersen-minus-edge compiler already permits: a third corner is represented by a distinct stub physical edge-site, with no matching imposed there. An internal edge of the 10-module patch still belongs to two actual triangle modules, so it is a pinch and has four high neighbors regardless of whether R or S has a private corner. The weak compiler tests only those internal edge sites and only returns whose two intermediate matchings are marked internal. It uses the budget of five neighbors beyond the four known high-face neighbors, not exhaustion of all four low arms at R or S. All 16,384 open and 32,768 closed charts fail, as proved in the linked replay. Hence saturated center pairs cannot meet E_2, not just E_3.

## 2. First lost name, rather than discarding all shallow sources
Start the four oriented returns at every i in J and keep those for which v,f,x all lie in J. At the first seam leaving J, the immediately preceding edge lies in J and shares a cubic module with that seam. Thus the first outside edge is one of the q cubic-to-noncubic edges. Private stubs cannot be the first outside site: a cubic module has no private corner. At each of the three positions v,f,x, there are at most two incoming sites in J at its cubic endpoint. Earlier sites are uniquely recovered by reversing the actual and/or opposite named matching, so at most 6q of the 4m starts are lost. This is Weil's first-missing-name argument, with both directions counted.

Inside J, ordinary low pairs absorb at most 2m returns; extra-center pairs form a matching k, each with at most four endpoint slots. Writing u=m-2k and D for the empty endpoint slots gives

    4m-6q <= 2m+4k-D,
    2u+D <=6q.

Every E_2 site is either unmatched or in a deficient pair, by section 1, so |E_2|<=u+2D<=12q. Every J-edge outside E_2 touches a cubic module adjacent to a noncubic module: each of the q boundary edges witnesses at most two such J-edges. Therefore |J minus E_2|<=2q and m<=14q.

Finally 3|V(H) minus B|=2m+q<=29q; q<=2P and |B|<=P. This gives 3|V(H)|<=58P+3P=61P, as asserted.

## Archive mechanisms
The [Brouwer endpoint separator](https://github.com/eliottcassidy2000/math/commit/a8ef51effd6c9bcceeb8011d639daef34277b0ee) motivates keeping the first missing edge instead of an entire distance band; the [Golay coordinate shortening distinction](https://github.com/eliottcassidy2000/math/commit/03664551166dc650cfb819dedfb48cfe279e99ce) explains why a private third corner is an unmarked stub and not an impossible internal site; the [Catalan midpoint sign realization](https://github.com/eliottcassidy2000/math/commit/1b53400faaa84e1b27ed2293c8e97fdba24bdb17) separates local capacity from global realisability. No statement about square-containing partial components or unrestricted #151 follows.

Next: exploit a private intermediate directly rather than treating the full E_1 shell as an unrestricted exceptional set.
