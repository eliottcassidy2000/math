# Near eleven-cycles see the third OA comparison moment

Continue the [length-ten overlap correction](kaczynski_moore57_near_decagons_oa_variance_20261211.md)
in the conditional fifteen-copy case. Keep its shared-column
pair set \(P_3\) and comparison counts \(c_{uv}\), and write
\(P_2\) for unordered near pairs at distance two. Then
\[
 \#C_{11}(D)=24{,}904{,}278{,}283{,}500{,}000
       +\sum_{\{u,v\}\in P_2}c_{uv}^{\,3}
       -77\sum_{\{u,v\}\in P_3}(c_{uv}-2)^2 .
\]
The additional statistic at this length is cubic, not just
the variance already seen by decagons.

## The first pentagon–hexagon overlap rule

In a girth-five graph a nonsimple cyclically nonbacktracking
walk of length 11 splits at a repeated vertex into a pentagon
and a hexagon. The intersection of such a pair is either
a shared path (with at least one edge) or one or two isolated
vertices. Indeed an adjacent pair on the pentagon is also an
edge of the hexagon if both labels occur, since a chord of
a hexagon gives a shorter cycle. A nonadjacent pentagon pair
either shares its unique two-step path or consists of opposite
hexagon sites. Three disconnected labels on the pentagon
would contain an edge and a lone label, which cannot be
opposite both ends of that edge in the hexagon. All five
pentagon labels cannot occur in the induced hexagon.

For a pair with \(t\) common vertices, root the two-cycle
concatenation at any one of them. With a shared path,
orientations must agree along it, giving four choices of
order and orientation at each root; with no common edge
there are eight. Each resulting directed cyclic walk has
\(2t\) such marked starts (the repeated vertices), and has
length 11 with no smaller period. This double count works
even when splitting at different repeated vertices exchanges
the two routes inside a theta graph: the number of repeated
vertices stays \(t\). The correction to the number of
oriented rooted walks is therefore 22 per path-sharing pair
and 44 per isolated-vertex intersection pair.

Let \(V_*\) and \(E_*\) sum pentagon-count times hexagon-count
at each vertex or edge, respectively. Let \(Q_*\) sum that
same product over undirected two-step paths. Let \(I_2\) count
pentagon–hexagon pairs whose only common vertices are a
nonadjacent pair. The correction after division by 22 is
\[
                  2V_* -3E_*+ Q_* -2I_2.
\]
For a shared path of lengths 1, 2, 3, its coefficients are
\(2(j+1)-3j+(j-1)=1\); for one or two isolated vertices
they are both two.

## Read the needed path overlaps from the OA

On a pair in \(P_2\), the unique two-step path lies in
\(a=26+c\) pentagons. It lies in \(1145-2c\) hexagons:
\(D^4\) on this pair is \(1269-2c\) by the [adjacency identity](kaczynski_moore57_near_far_spectral_reflection_and_pentagon_transfer_20261211.md)
and \(DC=90J-6(E+15I)\). The \(3\cdot42-2=124\)
nonsimple four-step walks insert a spur on the two-step path;
one duplicate occurs at each of its two edges. The other
four-step paths cannot intersect its internal vertex by girth.

Any two distinct three-step routes between the same distance-two
pair are internally disjoint. Sharing a same-position interior
vertex would give a 4-cycle; sharing one at reversed positions
would make it their unique two-step intermediary, which a
three-step route cannot visit. Thus the pair is opposite in
\(\binom a2\) hexagons. Exactly two of the \(a\) pentagons
through its two-step path share a three-edge route with any of
these hexagons, leaving \(I_2=\sum_{P_2}(a-2)\binom a2\).
Combining these counts,
\[
       -Q_*+2I_2=\sum_{P_2}(c^3+77c^2+781c-14170).
\]

The marked uniform edge counts are 1156 and 46765 for
pentagons and hexagons, respectively (the latter follows
also from the directed-edge [Bass resolvent](https://doi.org/10.1142/s0129167x92000357)).
Thus \(V_*=59{,}601{,}524{,}850{,}000\) and
\(E_*=2{,}838{,}167{,}850{,}000\).
The odd nonbacktracking trace at 11 is
\(550{,}329{,}833{,}407{,}200{,}000\) from the known
degree-42 spectrum. Subtract the overlap correction,
using \(\sum_{P_2}c=4{,}725{,}000\) and
\(\sum_{P_2}c^2=15{,}750{,}000-\sum_{P_3}(c-2)^2\)
from the OA pair counts, to obtain the claimed formula.
