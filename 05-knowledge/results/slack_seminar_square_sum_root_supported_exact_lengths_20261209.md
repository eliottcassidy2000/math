# Exact square-sum path lengths with a restricted root support

Extend [Gauss's exact support components and parities](slack_seminar_square_sum_root_support_components_20261209.md) and the [full-budget exact-length construction](slack_seminar_square_sum_exact_lengths_full_budget_20261209.md). The triangle correction in the unrestricted graph need not exist in a supported component. Instead a monochromatic four-cycle corrects length by 2 and works even in the bipartite case.

**Theorem.** Fix an even M and a nonempty allowed root support \(S\bmod M\). Let h and reference class \(r_0\in S\) be as in the support-component theorem. After deleting Z, prescribed disjoint pairs can all be joined by simple genuine square-sum paths of their exact designated lengths \(\ell_i\), using only roots in S, whenever \(\ell_i\ge L_M\), \(|Z|+\sum_i\ell_i\le c_M\sqrt N\), and for \(\kappa_i=\ell_i\bmod2\) each pair satisfies
\[
 x_i-(-1)^{\kappa_i}y_i\equiv\kappa_i r_0^2\bmod h.
\]
Thus the already necessary parity/component test is sufficient for every sufficiently long designated length in the square-root routing budget. The positive constants are uniform among supports at fixed M. The statement does not prescribe raw root counts.

## A loose chain of monochromatic +2 switches

Choose positive integers \(A\equiv1\bmod M,\ B\equiv0\bmod M\) with \(A/B\) a sufficiently large fixed ratio, and set \(Q=A^2+B^2,\ C=A^2-B^2,\ D=2AB\). Then \(Q,C\equiv1\bmod M,\ D\equiv0\bmod M\), and \(C^2+D^2=Q^2\). The four roots
\[
 Qt,\ (C+D)t,\ Qt,\ (C-D)t,\qquad t\equiv r_0\bmod M
\]
all have color \(r_0\), and their alternating square sum vanishes exactly. In the square-reflection walk starting at a site \(x\in I=[N/5,3N/10]\), the intermediate vertices are
\[
 y=Q^2t^2-x,\quad
 x+((C+D)^2-Q^2)t^2,\quad
 (C-D)^2t^2-x ,
\]
then x again. Restrict t so the first neighbor y is in I. This is a proportional square interval, giving \(\Omega_M(\sqrt N)\) choices in the fixed residue class. Because \(D/Q\) is a small positive constant, the other two vertices also lie in \([1,N]\): all three square labels are close to \(x+y\in[2N/5,3N/5]\). Each displayed intermediate is a strictly increasing function of t; collision with a forbidden vertex excludes at most three choices, and coincidences within the cycle exclude only \(O(1)\) choices (the nonzero quadratic coefficients are distinct). This gives a simple 4-cycle with ports x,y in I. Its two x-to-y routes have lengths 1 and 3.

Starting at any fresh core site in the desired component, repeat with y as the next port, avoiding all previous nonport vertices. For a fixed number T of switches the result is a loose chain of cycles sharing only consecutive ports. Its available end-to-end lengths are \(T,T+2,\ldots,3T\). Every edge has the one root color \(r_0\), even if other support classes are needed to connect different regions. In a two-class component either part has linearly many available sites in I, since h is fixed, so there is no shortage of starting ports.

## Add one rigid trunk and use bounded connectors

Remove used vertices and all other terminals. The supported graph's degree is still \(\Omega_M(\sqrt N)\) when measured even just with color \(r_0\): for each x the available sum interval has length \(N-O(1)\) and admits \(\Omega_M(\sqrt N)\) roots of that color. Thus a rigid path of any requested length below a sufficiently small multiple of \(\sqrt N\) can be greedily grown in the relevant component (start from any vertex in it). Also the support theorem gives a uniform bound \(D_M\) on simple connecting paths of any compatible parity after the exclusions.

Fix T so \(2T\ge3D_M\) and take \(L_M=3T\). For a requested length \(\ell\), reserve a rigid trunk of length \(\ell-3T\), then a disjoint loose T-switch chain in the same component. Join the requested start to the trunk entrance, trunk exit to switch-chain entrance, and chain exit to the requested end, using three bounded connectors that avoid all other reserved vertices. A length-zero trunk is a single joining vertex. In a bipartite component connector parities are forced, and the overall parity is correct automatically by the hypothesis. In a one-class component choose the last connector's parity so that the resulting length with the T-edge base route has parity \(\ell\bmod2\). If the connectors total b≤\(3D_M\), the switch chain must supply \(3T-b\), which lies between T and 3T and has the required parity. This gives the exact length.

The construction uses \(O_M(\ell)\) vertices per pair, so sequential routing keeps the exclusion budget within the robust support theorem for sufficiently small \(c_M\). It does not insert a prohibited root class even into the short correction gadgets.

## Local pancyclicity and simultaneous anchored cycles

An independent proof of the support exact-length theorem was [reported by Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1796859771513429), using two equal differences of squares rather than the fixed rational rotation used here.

As a corollary, **every surviving supported edge** belongs to a simple supported cycle of each sufficiently large length up to (c_M\sqrt N) in its allowed parity: even lengths in a two-class component, and both parities in a one-class component. This is edge-local and survives the small deletion budget, not just a statement that a component has some cycle of a requested length. To see it, make the endpoints of the marked edge the prescribed pair and ask for a path of one fewer edge. Its endpoints cannot be joined by that marked edge within this simple path because its length is larger than one. Closing by the marked edge gives the cycle. More generally, prescribe any collection of pairwise vertex-disjoint surviving anchor edges and any admissible cycle length for each, within the same total square-root budget. Prescribe their endpoint paths simultaneously and close each one by its own anchor. One obtains vertex-disjoint cycles realizing all the marked lengths, and can mix these cycle requests with unclosed linkage requests on disjoint terminal pairs.
