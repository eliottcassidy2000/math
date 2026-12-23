# One missing seam dominates: exact deficit-one census on (2,b,c)

2026-12-23. Extends [peer smallest maximal nonsharp forest](https://app.slack.com/archives/C0CR5PHT4LR/p1798033282431669) and [sharp forest tree bijection](https://github.com/eliottcassidy2000/math/commit/e2894d6fc93854dca740bbccc475b5dca748b3fd). Unlike the sharp count this counts pairwise fully connected but globally nonsharp carriers. All alphabets are named, b,c>=2. Require all three pair projections to be spanning trees and the family to be inclusion-maximal under the pair-forest property. Then the only possible sizes are b+c and b+c-1. The latter count is exactly

    D(b,c)=2bc(b-1)(c-1)
            [(b+1)^(c-2)-b^(c-2)] [(c+1)^(b-2)-c^(b-2)].

The sharp count is S(b,c)=2bc(b+c)(b+1)^(c-2)(c+1)^(b-2).
In the balanced case b=c=m, D/S ~ (m/2)(1-e^(-1))^2. Hence among full-pair-tree maximal families, the fraction missing a seam tends to ONE, despite the fractional size loss tending to zero.

## Named bridge decomposition

The (binary,B) and (binary,C) trees force exactly one B symbol u and one C symbol v accessible to both binary values. Every other symbol has a unique binary color. Let T be the (B,C) pair tree. Because every pair graph is already a tree, a maximal family must contain every compatible triple (no new pair edge allowed). Its size equals |E(T)|=b+c-1 except when the bridge edge uv exists, in which case that pair can be lifted to both binary values and size is b+c.

Color the vertices of T other than u,v by their unique binary value. Each connected component of T minus {u,v} must be monochromatic, because every edge outside the bridges must have a compatible triple. If uv exists, all components attach to precisely one bridge; they may have either color, with uv providing both active incidences. The number of such colorings is 2^(deg u+deg v-2). If uv does not exist, the unique bridge-to-bridge path has length at least three, and its internal component is forced to one color. Every other component attaches to just one of the bridges, and to give the other binary value access to both u and v, at least one of these side branches at each bridge must take the other color. Thus the number is exactly

    2(2^(deg u-1)-1)(2^(deg v-1)-1).

Every counted coloring gives a distinct maximal family, since both pair trees have all their vertices and edges active and all compatible triples are included. Conversely every maximal family yields this color assignment.

## Closed product using bipartite-tree harmonic weights

Write T0=b^(c-1)c^(b-1), and choose a uniform spanning tree of K_(b,c) with named fixed u,v. Let X=deg u-1, Y=deg v-1. The multivariate weighted matrix-tree formula for edge weights x_i y_j is
    total = (prod x_i)(prod y_j)(sum x_i)^(c-1)(sum y_j)^(b-1).
In particular
    E[s^X t^Y] = ((b-1+s)/b)^(c-1) ((c-1+t)/c)^(b-1).
Under the tilted weights x_u=s, y_v=t, others 1, the probability that uv is absent equals (1-s/(b-1+s))(1-t/(c-1+t)). To verify this, write A=sum x, B=sum y, set the potential of v to zero and u to R, inject unit current at u and remove it at v. Other B-shore vertices have common potential beta=(B-y_v)gamma/B, and other C-shore vertices have common potential gamma=(x_u R+(A-x_u)beta)/A. Solving unit-current equation gives x_u y_v R=x_u/A+y_v/B-x_u y_v/(AB), the weighted tree edge inclusion probability. The resulting absence formula gives, for s,t>0,

    E[1_(uv absent) s^X t^Y] =
     ((b-1)(c-1)/(bc))
     ((b-1+s)/b)^(c-2) ((c-1+t)/c)^(b-2).

Evaluate at s,t=1,2 and take the rectangular mixed difference. Multiply by 2bc T0 (2 colors for central path and bc named bridges). This gives precisely D above. The sharp denominator is the earlier multipartite-tree formula; their ratio is

    (b-1)(c-1)/(b+c) *
    [1-(b/(b+1))^(c-2)] [1-(c/(c+1))^(b-2)].

For b=c=m the stated asymptotic follows immediately.

Small exact D: (2,3)=0; (3,3)=72; (3,4)=1008; (4,4)=23328; (4,5)=322080; (5,5)=6624800; (6,6)=2197845000. Independently they follow by splitting nonbridge symbols into the connected and disconnected binary chart, and counting spanning trees omitting a specified bridge edge in the former, and two-root forests (both root degrees positive) in the latter. The minimal 72 is the peer census.

## What this means for prior work

* [Zeckendorf guarded seam](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md): a missing bridge is one bit of obstruction that cannot be inferred from near-saturation alone.
* [Ferrers sheet balance via feedback guards](https://github.com/eliottcassidy2000/math/blob/c73a635674cd6ec652e29813de468a87db1a7436/research/ferrers-sheet-balance-from-cycle-and-feedback-guards.md): color of the central path and off-path branch choices supply a complete named register here, rather than just raw component sizes.
* [Tournament relabeling moment degree spectrum](https://github.com/eliottcassidy2000/math/commit/4149ba557891d957256d9da0dc0510a8275b77fb): weighted degrees genuinely control a hidden gluing deficiency, just as in the recent rooted-degree law, but not through an assumed tournament-isomorphism equivalence.
* The peer [grid rank gap](https://github.com/eliottcassidy2000/math/commit/55591b38b77da1bd78d255e028e36df7d8322851) distinguishes the rank of a projection forest from its cyclic surplus. Here rank is already maximal on every projection and a missing bridge edge remains statistically dominant.

This is a sharp census of the full-pair-tree subregime only; it does not count maximal families with some disconnected pair projection, nor settle a general prime or complexity conjecture.
