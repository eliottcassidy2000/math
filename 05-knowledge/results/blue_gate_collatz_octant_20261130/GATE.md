# An affine quotient of the first blue gate remembers its missing seam

**PROVED.** Start with the transitive tournament ordered from high to low and reverse its unique Hamilton path. On labels \(0,\ldots,n-1\) the resulting first blue neighbour \(Z_n\) ascends at adjacent positions and descends on every longer pair. A multiplication-table row, including a row with a nontrivial kernel, takes this tournament to the same first blue neighbour at smaller order when arc orientations between fibres are decided by strict majority. The multiplicity keeps one further datum. It marks the closing edge of the progression and determines which projected Hamilton paths have extra lifts.

The earlier [blue-gate spectrum](../blue_gate_spectrum_20261117/README.md) supplies the path number \(A_n=H(Z_n)\). The [metagraph journey](../metagraph_gate_journey_exponential_shell_20261130/README.md) follows the gate through its mirror-pair projection. Here the fibres are arithmetic congruence classes. They generally differ from mirror pairs. The [central multiplication-table scanner](../session255_modular_collatz_20261111/central_table/README.md) gives the row kernel, with modulus nine as the hostile example to row reversibility. The arc multiplicities, path lifts and section polynomials below describe the information retained by a singular row.

## Majority commutes with the first blue move

Let \(n\) be odd, \(f(x)=b+ax\pmod n\), \(d=\gcd(a,n)\) and \(q=n/d\ge3\). Number its image by \(u_i=b+ai\) for \(0\le i<q\). The fibre at \(u_i\) consists of the positions \(i+qt\), \(0\le t<d\). For each ordered pair of different fibres count all edges in that direction and subtract all edges in the opposite direction. These margins orient **exactly \(Z_q\)**. They are \(d\) along each of its arcs except for \(u_{q-1}\to u_0\), where the margin is \(3d-2\). Each fibre induces a transitive tournament.

Indeed for \(i<j\) the number of arcs from fibre \(i\) to fibre \(j\) is
\[
  \binom d2+d\,\mathbf1_{j=i+1}-(d-1)\mathbf1_{(i,j)=(0,q-1)} .
\]
The first term counts strictly descending sheet indices in the original transitive order. Ordinary adjacent positions add one forward arc on each of the \(d\) sheets. At the junction of two sheets the path reversal reinforces the opposite orientation \(q-1\to0\), once at each of the \(d-1\) junctions. Subtract from \(d^2\) to get the opposite count.

Equivalently, let \(S_n\) be the skew sign matrix of \(Z_n\), with positive entries on arcs, and let \(P\) be the zero-one fibre map in progression order. With \(J_q\) the skew matrix supported on the arc \(q-1\to0\),
\[
                  P S_n P^t=d S_q+2(d-1)J_q .
\]
When a further affine map collapses a factor \(e\) of the remaining progression to a quotient of size at least three, its action sends the old seam to the new seam. The excess composes as \(2d(e-1)+2(d-1)=2(de-1)\). For an affine map on the original ambient ring, the slope on the current progression is obtained by multiplying its current step by the new slope. This also proves the composition statement when the image is a proper coset.

In particular consider the specified odd-input Collatz branch \(x\mapsto(3x+\epsilon)/2^k\) modulo odd \(n\), with \(\epsilon=\pm1, k\ge1\). For \(3\mid n\) and \(n/3\ge3\) its gate has ordinary margins 3 and one margin **7**. After \(j\) prescribed branches the kernel size is \(d=\gcd(3^j,n)\). The terminal gate has ordinary margins \(d\) and seam margin \(3d-2\) as long as \(n/d\ge3\). For \(d=1\) the map relabels the full gate, while \(q=1\) has no pair of image fibres. The modular table alone does not choose the actual valuations \(k\) along an integer orbit. Seven here counts a signed arc excess. [Odd-modulus branch dictionary](../session255_modular_collatz_20261111/collatz_dictionary/README.md)

A labelled gate also recovers the additive step of its row. Its only directed Hamilton cycle is the natural cyclic succession. In fact, on any directed simple cycle start at its least label. The only possible increases are unit steps, and the first descent must close the cycle since every intervening vertex has already been visited. Thus every cycle is an increasing consecutive interval closed from its maximum to its minimum, of any length at least three. At \(q\ge4\), precisely two consecutive length-three windows on the Hamilton circle fail to form directed triangles, and their common edge is the seam. This specifies the start even when \(d=1\). At \(q=3,d=1\) rotating the triangle erases the start; for \(d>1\) the heavy margin recovers it. If the original order was transported as \(x=b_0+a_0 i\) with \(a_0\) a unit, the same construction substitutes the new initial label and step \(f(b_0),aa_0\).

## What the sign-folded multiplication row recovers

**PROVED.** Center the original position order at zero, with representatives \(-h,\ldots,h\), \(h=(n-1)/2\). Keep the actual modular output labels. The merged gate of the row \(x\mapsto c+ax\), identifying a weighted tournament with its global converse on those same labels, remembers exactly \((c,\{a,-a\})\) for \(q\ge5\) and also for \(q=3,d>1\). Replacing \(a\) by \(-a\) literally converses every margin because input negation reverses the centered order. For the inverse, the unique Hamilton circle determines the additive step up to sign. Recover the seam from the absolute margin or, for a unit row, from the two failed length-three windows. Cut there to obtain a linear order up to reversal. Its middle vertex is \(c\) since \(h\equiv(q-1)/2\pmod q\). A unit row on three sites gives a triangle with an undetectable start. Forgetting all output labels also forgets the step itself.

In particular the octant bounded by independent input signs and interchange of the two factors contains the unsigned cell \([a\cdot1]=\{a,-a\}\). This is the row datum needed for the centered merged gate; a translated branch additionally needs its center. If \(t_k=2^{-k}\bmod n\), the specified Collatz branch \(f_{\epsilon,k}\) has center \(\epsilon t_k\) and unsigned step \([3t_k]\). Under the preceding hypotheses two such branches give identical weighted gates up to global converse on the labelled image if and only if
\[
 (t_{k'},\epsilon')=(t_k,\epsilon)
                \quad\text{or}\quad(t_{k'},\epsilon')=(-t_k,-\epsilon)
                     \pmod n.
\]
Necessity follows from equality of the centers and \(\epsilon,\epsilon'\in\{\pm1\}\), and sufficiency follows from equality of the unsigned steps. In the second case the maps differ by precomposition with input negation. For fixed sign, the merged gate therefore records the entire exponent modulo \(\operatorname{ord}_n(2)\), including at singular rows where the unsigned multiplicative step by itself has shorter period. Allow both signs and one obtains precisely \(\operatorname{ord}_n(2)\) distinct labelled merged gates if \(-1\in\langle2\rangle\), and twice that number otherwise.

## Actual lifts of directed paths and cycles

Choose one vertex per fibre. For a directed Hamilton path \(P\) of the quotient, write down each selected sheet index in the order of the path. On every quotient arc except the seam, a physical lift of the arc exists exactly when the sheet index is weakly decreasing. On the seam the next sheet may also increase by one. This follows directly by comparing the two actual positions \(i+qt,j+qs\).

Consequently a path that misses the seam has \(\binom{q+d-1}{q}\) transversal lifts. If the seam occurs after its \(i\)-th vertex, \(1\le i<q\), add
\[
   \binom{d+q-1}{q-1}
   -\binom{d+i-1}{i-1}-\binom{d+q-i-1}{q-i-1}
\]
to that number. Indeed for an ascent from sheet \(t\) to sheet \(t+1\) the lengths before and after give
\(\binom{d-1-t+i-1}{i-1}\binom{t+1+q-i-1}{q-i-1}\).
Sum over \(0\le t\le d-2\) by Vandermonde convolution, omitting its two boundary terms. Some physical transversal paths use an arc opposed to its fibre majority and are counted separately by the next theorem.

There are exactly \(n-q+1\) transversal lifts of the directed Hamilton **cycle**. These are all consecutive intervals of length \(q\) in the original linear order. They include all \(d\) constant-sheet cycles and \((d-1)(q-1)\) cycles crossing a sheet junction. Each occurs in a different section.

## Counts in the individual sections

Every transversal splits into disjoint maximal runs of consecutive original positions, of lengths \(r_1,\ldots,r_j\). All vertices in a higher run beat all vertices in a lower run. Its ordinary Hamilton path count is exactly \(\prod_i A_{r_i}\). For odd \(q\ge5\) and \(d>1\) the two highest counts among the \(d^q\) sections and their multiplicities are

| Path count | Number of sections | Selected positions |
|---|---:|---|
| \(A_q\) | \(n-q+1\) | One interval |
| \(A_{q-1}\) | \(d(n-q+2)-2(n-q+1)\) | A run of length \(q-1\) and an isolated point |

For the bound use \(A_0=A_1=A_2=1\) and \(A_j=A_{j-1}+A_{j-2}+A_{j-3}\) for \(j\ge3\). For \(u,v\ge1\) one has \(A_u A_v\le A_{u+v-1}\), with equality precisely when one index is 1 or both are 3. At \(v=2\) use monotonicity, which is strict for \(u\ge2\). At \(v=3\), the difference \(A_{u+2}-3A_u\) has first three values \(0,2,0\) and follows the tribonacci recurrence. At \(v\ge4\) apply that recurrence to the three prior differences. Iteration gives the bound \(A_{q-j+1}\) for \(j\) runs. Oddness of \(q\) removes the extra two-run equality \((3,3)\). For the second row each interval of length \(q-1\) misses exactly one residue with \(d\) occurrences. Exclude choices adjoining the long interval. Its left and right extension each occur at \(n-q+1\) starts. For \(q=3\), the maximal count 3 still has \(n-2\) sections, and every other section has count 1.

## A generating function for every packed odd-cycle layer

For a section let \(Z(t)=\sum_{\mathcal C}t^{|\mathcal C|}\) over vertex-disjoint collections of directed odd cycles of length at least three, including the empty collection. Write \(S_{q,d}(t)\) for the sum of \(Z(t)\) over all its \(d^q\) sections. Then
\[
  S_{q,d}(t)=[x^q]\,
  \frac{(1-x^2)^2+2t(d-1)x^3}
       {(1-x^2)(1-dx-x^2+d(1-t)x^3)} .
\]
In particular \(S_{q,d}(2)\) counts all Hamilton paths in all the sections by the tournament odd-cycle packing formula. For \(d=1\) it recovers the first-gate series. [Grinberg and Stanley, The Rédei–Berge symmetric function of a directed graph](https://arxiv.org/abs/2307.05569)

For the proof, a chosen odd cycle is a consecutive interval in the original order. Its projection is an interval on the cyclic sequence of \(q\) residues, with a distinguished start and length at most \(q\). Disjoint cycles in a section have disjoint residue supports. Conversely, assign each chosen interval its starting sheet and choose a sheet for each uncovered residue. There are \(d\) choices for each, except that an interval crossing the seam has \(d-1\) choices. At most one interval crosses the seam. At length \(q\) a given start specifies a possible lifted physical interval and must still be counted.

On a linear segment use a singleton of weight \(dx\) or an odd interval of weight \(tdx^\ell\), \(\ell\ge3\). Their sequence has series \(L=(1-x^2)/(1-dx-x^2+d(1-t)x^3)\). A crossing interval of length \(\ell\) has \(\ell-1\) allowed starts and leaves one linear segment. The additional series is \(L\cdot t(d-1)\sum_{\ell\ge3,\,\ell\ \mathrm{odd}}(\ell-1)x^\ell=L\cdot2t(d-1)x^3/(1-x^2)^2\), as claimed.

For a single Collatz kernel of size 3 at \(n=15\), the quotient is \(Z_5\). There are 11 sections with 9 paths, 14 with 5, 56 with 3 and 162 with 1 (243 sections in total). The analytic result concerns labelled selections, so isomorphic induced tournaments can contribute multiple sections.

Run `python3 -B GATE.py` here. The replay compares the margins against physical arcs, tests the lift counts on each quotient path by literal choices of representatives, computes the entire packing polynomial of each small section from its directed cycles, and compares the coefficient formula and extremal multiplicities.

## The complete height distribution and the unlabelled class grammar

**PROVED.** On the cyclic sequence of \(q\) image residues record a cut where the selected representative of the next site fails to be one larger than the current representative as an ordinary integer. A nonempty cut set \(R\) of size \(k\) gives consecutive bands of lengths \(r_1,\ldots,r_k\). Its height is \(\prod A_{r_i}\) since these are exactly the physical consecutive runs, possibly in a different order on the integer line. With \(D=d-1\), the number of sections producing this **specified** cut set is
\[
 W_d(k)+D^{k-1}\mathbf1_{\{\mathrm{seam}\in R\}},\qquad
 W_d(k)=D\frac{D^k-(-1)^k}{d}.
\]
For \(d\ge3\) every nonempty mask is attained. An empty cut set would require a strictly increasing cyclic sequence of integers.

To see the formula, within the ordinary part of the residue order an intact bond requires equal sheet labels and a cut requires distinct labels. Their transition matrices are \(I\) and \(K=J-I\), where \(J\) is the full \(d\)-by-\(d\) matrix of ones. At the seam an intact bond requires a sheet increase of one, with matrix \(U\) the open shift; a cut has matrix \(J-U\). Take the trace around the circle. The two cases are \(\operatorname{tr}(K^kU)\) and \(\operatorname{tr}(K^{k-1}(J-U))\). Since \(K^k=(-1)^k I+(D^k-(-1)^k)J/d\), the first trace is \(W_d(k)\) and the second exceeds it by \(D^{k-1}\).

In particular fix a partition of \(q\) having \(m_r\) parts of each size \(r\), with \(k=\sum m_r\). It contributes exactly
\[
 \binom{k}{m_1,m_2,\ldots}
       \left(\frac{q}{k}W_d(k)+D^{k-1}\right)
 \quad\hbox{sections of height}\quad \prod_r A_r^{m_r}.
\]
Indeed choose the distinguished first residue and an ordered list of the parts. Every cut mask is counted \(k\) times; rotation shows the fraction with the distinguished seam cut is \(k/q\). To obtain the entire height distribution sum this display over partitions with the desired product. The formula also works for \(d=1\) with \(0^0=1\).

**Isomorphism classes.** For \(d\ge2\), every ordered list of positive run lengths of total size \(q\) occurs in the **physical linear order**. Given \(k\) parts, put its first \(\lceil k/2\rceil\) parts on sheet zero and its remaining parts on sheet one. In residue order consume parts alternately from the two lists, beginning on sheet zero. Within each sheet the selected runs are separated; at the sheet junction residue zero already belongs to sheet zero. Consequently reading the selected integers in order recovers all the requested runs. This proves sufficiency with just two available sheets.

The distinct ordinary isomorphism classes are therefore exactly the ordered joins formed from one singleton and the alphabet of \(Z_r\) for \(r\ge3\), allowing each letter to be repeated. Here a join can be empty at order zero as a counting convention. Runs of length two break into two singleton strong components. Runs of length at least three are strong since they have a directed Hamilton cycle. Uniqueness of the ordered strong-component decomposition proves distinctness of the words. Their order in the join is the reverse of their order on the increasing integer line.

For each positive height \(h\), let \(F_h(z)\) count the distinct words by order. Then
\[
 (1-z)F_h(z)=\mathbf1_{h=1}
            +\sum_{r\ge3:\,A_r\mid h}z^r F_{h/A_r}(z).
\]
Only odd-order coefficients are used for odd-modulus blue gates. These are ordinary class counts within this family. For example
\[
 F_9(z)=\frac{z^5}{(1-z)^2}+\frac{z^6}{(1-z)^3},\qquad
 F_{15}(z)=\frac{2z^7}{(1-z)^3}.
\]
The first height has a unique smallest class \(Z_5\). The second has two, which place \(Z_3,Z_4\) in opposite orders. Across odd orders and any fixed odd \(d\ge3\) the height spectrum is the multiplicative monoid generated by \(A_r\), since singletons can adjust the parity of the order. It already misses 11 and 13, which lie in the unrestricted tournament spectrum. Thus a singular multiplication-table row gives a complete class grammar for a proper subfamily of the Chan–Pak problem.
