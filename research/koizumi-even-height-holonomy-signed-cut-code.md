# Even-height Koizumi strips gain exactly one marked holonomy bit

Continue the [ordinary cut-code calculation](https://github.com/eliottcassidy2000/math/blob/cef60d50c6af48194603be2f46def17d733f0a67/research/koizumi-cycle-smith-physical-complete-graph-cut-code.md) across the [free/binary threshold](https://github.com/eliottcassidy2000/math/blob/d6c7fb7804dfdbf7f5374e07afaec69b21f56020/research/weil-koizumi-signed-cycle-smith-all-heights.md). Write h=2m, g=gcd(m,n), R=m/g and s=n/g. Both signs have the same reduction on either shore. If s is odd this is the ordinary cut code on g sites, with multiplicity 2Rs per pair. If s is even, there is one additional holonomy bit ε. The complete named code consists of:
- Rs ordinary and Rs twisted copies of every unordered pair {u,v}, evaluating f_u+f_v and f_u+f_v+ε respectively;
- ms/2 copies of ε, from the s/2 layers with length i≡g mod 2g;
- m(s/2−1) zero reads on layers whose lengths are positive multiples of 2g.

## Exact derivation

In the first-layer ring F₂[y]/(y^m−1), the end condition remains multiplication by F_n=(y^n−1)/(y−1). Write m=2^α m₀ and n=2^β n₀ with both odd parts odd. The common roots of y^m−1 and y^n−1 have uniform multiplicity 2^min(α,β). After dividing out y−1 the only possibly changed multiplicity is at 1. Thus the gcd of F_n and y^m−1 is (y^g−1)/(y−1) if β≤α (s odd), and y^g−1 if β>α (s even). The first layer is a g-periodic word, even in the first case and unrestricted in the second. Integrate it to a potential on integer sites with f_(j+g)=f_j+ε. Each layer-i report is f_j+f_(j−i). In the even case i and i+g join the same two residues and differ by ε. Grouping the residues of i modulo 2g and remembering that layer zero is absent gives the multiplicities above.

Every nontrivial ε=0 word has weight 2Rs·w(g−w), where w is the number of potential ones on a single fundamental period. Every ε=1 word has exactly mn/2 ones: pairing complementary reports gives this for nonloop pairs, and the twisted loops supply the rest. Thus the complete code distance in the even case is min(2Rs(g−1),mn/2) for g>1, and mn/2 for g=1.

## Physical bank criterion

Assign each chosen physical site to its edge, marked ordinary or twisted; an ε read is a twisted loop. The code's minimum distance is the smaller of:
1. the ordinary min-cut, ignoring marks and loops (omit this constraint when g=1);
2. the least possible number of unsatisfied signed edge equations f_u+f_v=mark(u,v), minimizing over all vertex labels.

The first term checks errors with ε=0. The second checks errors with ε=1, including every selected twisted loop. Thus a bank can cover every pair and still fail to see holonomy if its marks are an exact difference of vertex labels; even a single twisted loop makes it visible. In particular the clean minimum is g sites, attained by a spanning tree and one twisted loop. This is the binary physical geometry accompanying the free rank transition, not a claim that free integral data are themselves binary.

## Replay

Exhaust every supported first-layer word for 2≤m≤14, 2≤n≤22, g≤8; use only even words when s is odd. Across 1,676 inputs the sliding sums agree at every site with the potential read, and their total weights agree with the two formulas.
