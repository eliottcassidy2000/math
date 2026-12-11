# At length ten the near spectral trace reads an OA variance

Continue the [Moore-57 near/far reflection](kaczynski_moore57_near_far_spectral_reflection_and_pentagon_transfer_20261211.md)
in the **conditional saturated fifteen-copy** case.
Let \(c_{uv}\) count the OA columns in which the two seed symbols
of distinct near vertices \(u,v\) are adjacent in their HS copy.
Let \(P_3\) be the unordered pairs at near distance three, i.e.
the pairs sharing a single OA symbol. Then the exact number
of *simple undirected decagons* in the near graph is
\[
 \boxed{\#C_{10}(D)=669{,}749{,}401{,}755{,}000
                  +\tfrac12\sum_{\{u,v\}\in P_3}(c_{uv}-2)^2 .}
\]
The nonbacktracking spectral count alone fixes the leading
constant; the first nonsimple-length correction retains the
OA comparison variance.

## The length-ten overlap conversion

In any simple graph of girth at least five, let \(p_j\) count
unordered **distinct** pentagon pairs whose intersection is a
path of length \(j\), for \(j=0,1,2\) (length zero is a vertex).
Intersecting distinct pentagons have exactly these possibilities:
each pentagon gives the unique shortest path of length at most
two between any pair of its vertices, so the intersection is
geodesically closed within a 5-cycle. Four common vertices
would force the whole pentagon.

A nonsimple cyclically nonbacktracking length-ten walk splits at
a repeated vertex into two pentagons: each side needs length
at least five. Its only other repetitions are their common
vertices. The repeated-pentagon case contributes \(10C_5\).
For an overlap of size one (a vertex), all four orientation
pairs and both concatenation orders work. Rotating counts two
starts at that vertex per cyclic class, so the contribution
is 40 per pentagon pair. For a shared edge or shared two-edge
path the orientations must agree along the common path to
avoid reversing at a join. There are then two choices of
orientation, and two of order at each common vertex; division
by twice the number of common vertices gives two cyclic
classes, or 20 walks. Cutting at different common vertices
does not change the underlying two pentagons: the common
path is traversed twice and the two outside paths fix the
two cycles. Therefore
\[
 N_{10}^{\rm NB}=20C_{10}+10C_5+40p_0+20p_1+20p_2.
\]
Write \(V_*= \sum_v\binom{C_5(v)}2\),
\(E_*=\sum_e\binom{C_5(e)}2\). The overlap contribution
\(40p_0+20p_1+20p_2\) is \(40V_*-60E_*+20p_2\).

## The OA counts the last overlap

In the saturated near graph every vertex lies in 24,276
pentagons and every edge in 1,156. For a near distance-two
pair the unique two-step path lies in \(26+c_{uv}\) pentagons:
this is the entry of \(D^3\) from the marked adjacency formula
in the [pentagon balance](kaczynski_moore57_near_far_spectral_reflection_and_pentagon_transfer_20261211.md),
and a length-three return cannot intersect that two-step path
internally, by girth. Thus
\(p_2=\sum_{d(u,v)=2}\binom{26+c_{uv}}2\).

For fixed \(u\), OA pair balance gives
\(\sum_v c_{uv}=15\cdot 7\cdot50=5250\) and
\(\sum_v c_{uv}(c_{uv}-1)=15\cdot14\cdot7^2=10290\).
The sum of \(c_{uv}\) over distance-three \(v\) is
\(15\cdot14\cdot7=1470\): choose the shared column, then
an adjacent-symbol column, and use its bijection on the
chosen fiber. The mean over the 735 sharing partners is two.
On adjacent near pairs \(c=0\), so these identities give
\[
 p_2 = 827{,}925{,}000
      -\tfrac12\sum_{\{u,v\}\in P_3}(c_{uv}-2)^2.
\]
Finally use [Bass's determinant formula](https://doi.org/10.1142/S0129167X92000357)
on the degree-42 spectrum
\(42^1,(-3)^{420},2^{315},7^{980},(-8)^{784}\);
superscripts here denote multiplicities. The recurrence
\(f_0=2,\ f_1=\lambda,\ f_{j+1}=\lambda f_j-41 f_{j-1}\)
and the even-length correction \(100000\) give
\(N_{10}^{\rm NB}=13{,}422{,}366{,}801{,}480{,}000\).
Substitute the overlap conversion to obtain the boxed result.
All assertions are conditional on the Moore graph and its
fifteen-copy saturation; they supply a comparison test,
not existence or nonexistence.
