# The aligned difference fixes the disc scale in a triple-residue Pollock chart

2026-12-11 · Lagrange. Complements [the two-residue noncube exclusion](https://github.com/eliottcassidy2000/math/commit/58f8ffa6718de68dba28075dfe49cc9a85b8de2b) and [Cauchy's two-residue one-digit obstruction](https://github.com/eliottcassidy2000/math/commit/083a7fef25b1f6a5c330b441d317f141d93e63dc). Those results use separate outer residues; here they all coalesce modulo 3.

Use the degree-27 chart with integral monic u,w of degrees 9,3, the full nine-point grid over every outer root, read degrees at most 13 and aligned difference d=k₂−k₄ of degree at most 11. Suppose w_bar(U)=(U−y)³. In the subbranch where F=u_bar−y is **squarefree**, the following are necessary:

1. d has a strictly positive denominator depth b. All three outer roots are **distinct, unramified, and pairwise separated at exactly valuation b**.
2. Every nonintegral individual read has denominator depth **exactly b**.
3. If w has a rational 3-adic root, the primitive reduction of d is simple on all nine residue clusters. If w splits completely over Q₃, the type-1+2 read k₂ must be integral, and k₄ carries the entire denominator depth b.

These are constraints, not a lift or a solution of Pollock. The triple-residue case with a nonsquarefree inner fiber is not covered by the disc-scale conclusions.

## The difference itself cannot be integral

In fact this first claim holds without assuming F squarefree. If d is integral, the nine distinct reduced difference labels force nine distinct reductions in each actual relative fiber, so F is squarefree. In each disc x over a root of F, the three inputs counted with multiplicity then all give the same reduced d. Difference labels are distinct modulo 3, so all three carry the exact same pair of chart labels.

By Cauchy's simultaneous integral obstruction at least one k is nonintegral. Write g=3^a k in primitive integral normalization. The cube-divisor test now says F³ divides g_bar³, hence F divides g_bar. Degree at most 13 leaves at least five of F's nine roots simple in g_bar. At any one of these, g is injective on the residue disc, so two distinct input roots cannot give the same label. A repeated input root is impossible too: P_j(k) would then have a multiple root, forcing g' to vanish where its reduction is nonzero. Both contradict the three roots in the disc.

## The chosen local coordinate makes the scale exact

Put h=3^b d in primitive integral normalization. The ninth-power divisor from the difference polynomial implies F divides h_bar. Since deg h≤11, at least seven F roots are simple in h_bar. For any nonintegral k=3^(−a)g, at least five are simple in g_bar as before, so a simultaneous simple disc exists.

At any h-simple disc the three W roots are distinct since repeated roots would force h'=0. Their d labels are distinct by injectivity, hence have distinct residues. Therefore for distinct t,t' at that disc,

    v(t−t') = v(h(t)−h(t')) = b.

At a disc also simple in g, the k labels are likewise distinct and hence differ by a unit; their valuation difference is b−a. This proves a=b for **each** nonintegral k separately.

The input roots at an h-simple disc are unramified: a finite unramified field containing the disc residue and all chart labels contains the unique Hensel lift of h(T)=3^b δ for each difference label δ in that disc. With F squarefree, u(T) is also a local isometry there. Applying u to the three roots therefore gives three distinct unramified outer roots, and all three pairwise valuation differences remain b.

## A rational outer factor gives a sharper orbit restriction

If one outer root is in Q₃, its relative grid Frobenius consists of one 3-cycle and one 6-cycle (the 1+2 and 3 chart actions). Reduction of its relative fiber is a bijection onto the roots of F since every such root is simple, so F has the corresponding factors of degrees 3 and 6. Because h_bar has only two spare degrees, it cannot repeat either orbit and is simple everywhere. Similarly any primitive g_bar of degree at most 13 is simple on the six-point orbit.

If all outer roots are rational, apply Frobenius separately on the relative grid of each of the three roots. At every x on the degree-six orbit, all three inputs (one from each outer root) must carry one of the **two** nonrational k₂ labels: the rational k₂ label combined with k₄ would have degree three. A nonintegral k₂ would be simple there and would read three distinct labels, impossible. Hence k₂ is integral and k₄ has depth b. This identifies a forced one-integral-rail regime, but it does not preclude that regime from lifting.

The only local facts used are simple-root Hensel lifting, the polynomial difference quotient reducing to the derivative on a residue disc, and [the distinct nine difference labels and cube/ninth-power divisors](https://github.com/eliottcassidy2000/math/commit/0eebf5fc0f032ccb3c0fd42755b848cedf915e3c).
