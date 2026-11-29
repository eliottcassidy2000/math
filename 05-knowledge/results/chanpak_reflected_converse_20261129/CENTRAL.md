# Choosing a reflected shell and bounding the search over every spine

**PROVED.** On a transitive exterior, a central pair whose gain varies under reflection admits at most two effective reflected words for any prescribed gain. For the neutral seed \(001,010\), the two words giving a gain of two are \(10\) and \(11\). They cross the exact midpoints **340** and **1286**. For pairs whose gain survives every reflection, the allowed differences are exactly antisymmetric under reversing the exterior. A single central bit then permits a binary carry realizing arbitrarily many shared directed squares.

**FINITE-EXACT with an all-orders bound.** Among all pairs of ports on a transitive exterior of any size, there are 723 distinct unit-crossing midpoints at most 8,300. These include the perfect numbers 28 and 496. The nearest attainable midpoints on either side of 8,128 are 8,124 and 8,130. A ten-vertex tournament is already known to cross 8,128. The exact minimum number of directed triangles left after deleting the two arc endpoints is **five**, over every tournament order. A twelve-vertex witness realizes all five through one site. The strong-component exclusion and attaining witness are given below. [Minimum-order perfect-center certificates](../chanpak_support_birth_grammar_20261122/PERFECT-BIRTH-SEAMS.md) The subclass whose gain survives every reflected shell attains 63 midpoints up to 8,300 and misses each of 28, 496 and 8,128.

## An exact reflected-word inverse

Use the [transitive-exterior weights and shared-square criterion](../pfaffian_pentagon_boundary_20261129/PORTS.md). A bit \(a_i=1\) means that the first port beats site \(i\) of the transitive exterior; \(b\) denotes the second port. The mutual arc points from first to second before reversal. Put \(d_i=a_i-b_i\) and let \(g=(H_{\rm after}-H_{\rm before})/2\). For a central word pair of length \(r\ge1\) define
\[
 L=\sum_{i=0}^{r-1}d_i(2^i+2^{r-1-i}),\qquad E=d_0+d_{r-1}.
\]
Append \(s\) on the left of each port pattern and its reversed bitwise complement on the right. Let \(v\) be the ordinary binary value of \(s\), most significant bit first, and \(e=v\bmod2\). The new half-gain is
\[
                              g'=g+(vL-eE)/2 .
\]
Indeed the old weight of site \(i\) increases by \(v(2^i+2^{r-1-i})/2\); subtract \(e/2\) for each end it occupies because an immediately adjacent exterior site contributes no weight. The two ports agree on the added sites. Initial zeroes of \(s\) only add ordered sources and sinks, leaving both endpoint heights unchanged.

If \(L\ne0\), for a desired half-gain \(h\) compute the two rationals
\[
                          v_e=\frac{2(h-g)+eE}{L},\qquad e=0,1 .
\]
Keep the nonnegative integers of the indicated parity, expand them into binary and evaluate the two heights by the [three-run path transfer](../pfaffian_pentagon_boundary_20261129/reflected_ports.py). These are all the possible effective words. In particular the seed \(001,010\) has \(g=0,L=E=1\); its two positive-gain-one words give heights \(339,341\) and \(1285,1287\) as asserted. Its port sets differ in one position in each direction, so both tournaments share exactly one directed four-cycle with the flipped arc as diagonal.

If \(L=0\), one has \(d_i+d_{r-1-i}=0\) at every site. To prove this, write \(z_i=d_i+d_{r-1-i}\). It is a palindromic word in \(\{-2,-1,0,1,2\}\) with \(\sum z_i2^i=0\). For length at least two, its boundary coefficient must be even. A boundary of absolute value two outweighs even the maximum possible sum of the interior coefficients. Thus both ends vanish; divide by two and continue. A single central coefficient must likewise vanish. The converse is immediate. Hence \(E=0\) and all shells preserve the gain. Testing only the shell \(10\) detects this property. Equivalently one may independently exchange a chosen subset of asymmetric mirror pairs of \(a\), retaining all other bits. If \(t\) mirror pairs are exchanged then \(|a\setminus b|=|b\setminus a|=t\). The flipped arc is the diagonal of exactly \(t^2\) directed-square supports before and after the flip.

## A parity change in the central charge

Put \(q_j=a_j+a_{r-1-j}-1\). A complementary mirror pair has charge zero, an equal pair has charge \(+1\) or \(-1\). The individual weight difference \(w_{r-1-i}(a)-w_i(a)\) is
\[
 -\sum_{j<i-1}2^{i-j-2}q_j +\sum_{j>i+1}2^{j-i-2}q_j .
\]
This follows by applying the weight formula to the reverse-complement of \(a\), whose weights are reversed. It gives the signed cost of exchanging one mirror pair with \(i\) on the left. The total half-gain is the sum of its signed costs with signs determined by the two bits of each exchanged pair.

For an odd exterior of \(2m+1\) sites, assume every mirror pair is complementary. The central bit is the only charge. At distances \(1,2,\ldots,m\) from the center the absolute exchange costs are
\[
                                0,1,2,4,\ldots,2^{m-2}.
\]
Consequently every \(t^2\), \(1\le t\le m\), occurs as the number of shared squares of an exact unit crossing when \(m\ge2\). For \(t<m\), take the highest of \(t\) consecutive positive costs with one sign and each smaller power of two with the opposite sign. The net is one. For \(t=m\) also use the zero-cost pair. In fact this describes all unit exchanges up to the sign of the gain. With largest chosen cost \(2^j\), reaching one requires every smaller cost in the opposite direction, since their combined absolute value is \(2^j-1\). The zero-cost pair remains free.

On an even exterior of \(2m\) sites, use equal bits at the two central sites and complementary pairs elsewhere. The corresponding costs outwards from the central pair are \(1,3,6,12,\ldots\). The first noncentral pair is therefore the **only** possible unit exchange. Reduction modulo three forces its sign, and a signed sum of distinct higher powers of two can vanish only if none is used. This conclusion concerns this specified charge pattern.

For an explicit growing family put
\[
 a=1\,0^k\,0\,1^k\,0,\qquad b=0\,1^k\,0\,0^k\,1,\qquad k\ge1.
\]
There are \((k+1)^2\) shared squares and the exact midpoint is
\[
                          M_k=4-8\,3^k+9\,4^k+6\,9^k .
\]
If the innermost pair is left unchanged, there are \(k^2\) shared squares and the midpoint for \(k\ge2\) becomes
\[
             J_k=10-\tfrac12 2^k-16\,3^k+\tfrac{19}{2}4^k-\tfrac{10}{3}6^k+6\,9^k.
\]
For the first expression the two runs of length \(k\) form transitive blocks having uniform exterior comparisons. In the second expression isolate the innermost sites first, leaving blocks of size \(k-1\). At most three separate visits to such a block are possible, since deleting the ports leaves three increasing path fragments. The number of ways to fill \(h\) prescribed visits, \(1\le h\le3\), is \(h!{k\brace h}\), using \(k-1\) for the second expression. The midpoint thus lies in the span of exponentials with bases \(1,2,3,4,6,9\) for positive block sizes. Evaluating the exact transfer at the first six positive block sizes determines the coefficients uniquely by Vandermonde. The [replay](central_seeds.py) performs these six exact evaluations for both expressions.

For every \(k\ge10\),
\[
                             v_2(J_k)=4+v_2(k).
\]
The terms with an even base have valuation at least \(k-1\). The other three combine as \(2(3^k-1)(3^{k+1}-5)\). For odd \(k\) the two factors in parentheses have valuations one and two. For even \(k\) the first has valuation \(2+v_2(k)\) by factoring successive differences of squares, and the second has valuation one. In both cases \(4+v_2(k)<k-1\). Thus \(k=2^{56}\) selects exactly the dyadic valuation of the exponent-61 perfect number. The magnitude excludes an exact crossing there for this sequence: for \(k\ge10\) any candidate requires \(2^{56}\mid k\) while one of the port inversions already spans \(2k+2\) sites in index distance, giving a height larger than the target by the bound below. The indices \(1\le k<10\) are too small even for the total upper bound \(2\cdot 3^{2k+3}\) from the run transfer.

## A finite target inverse for unbounded exterior order

Call \(i<j\) an inversion of a port if its bits there are \(1,0\). An inversion of span \(j-i=D\ge2\) guarantees at least \(1+2^{D-1}\) Hamiltonian paths on each side of the flip. Every even subset of the \(D-1\) intervening sites gives a distinct directed odd cycle through this port and the two endpoints. The odd-cycle packing formula gives weight two to each individual cycle and one to the empty packing. This bound survives the addition of the other sites and the physical flip. It also holds at \(D=1\), where the directed triangle gives three paths. [Grinberg and Stanley, odd-cycle expansion](https://arxiv.org/abs/2307.05569)

Fix a maximum even midpoint \(B>14\) and put \(D=1+\lfloor\log_2(B-2)\rfloor\). A unit crossing of midpoint at most \(B\) has no inversion longer than \(D\). Remove any initial common 0 site or final common 1 site of the two ports; these are ordered singleton summands, so both heights are unchanged. In the remaining exterior at least one port beats the first site, and at least one loses to the last. If one port does both, the entire exterior has at most \(D+1\) sites. Otherwise the columns at the two ends are the same mixed column, say \(10\) after interchanging the port names. An incomparable pair has a column \(01\) between them. It gives one port an inversion to that position from the left, the other from that position to the right. Thus the exterior size is at most \(2D+1\). This covers every crossing of midpoint above 14 by the [shared-square theorem](../pfaffian_pentagon_boundary_20261129/PORTS.md). The comparable cases of smaller midpoint have reduced cores on at most five total sites, and the same bound suffices for all \(B>14\).

In the universal reflected class, remove a common \(0\) before and complementary common \(1\) after only when both are present together. In a remaining pair of length \(n\), if the two ports differ at either end one port has a full-length inversion by antisymmetry. The same holds for common first bit one and last bit zero. If the two boundary bits are both zero, some left-half position at which the ports differ has a one in one port, and that port has an inversion to the last site. If the two are both one, take a right-half differing position and use the first site. Thus there is an inversion of span at least \(\lceil n/2\rceil\), so \(n\le2D\). Antisymmetry implies that such a differing position on each side exists whenever the half-gain is nonzero.

For the unrestricted pairs, on a spine longer than \(D+1\), normalize the two end columns to \(10\) as above. The first port can be chosen freely only in positions \(1,\ldots,D\), and the second only in positions \(n-1-D,\ldots,n-2\), using zero-based indices. All other bits are forced. For each first port the subset-sum equation selects the second ports of either half-gain \(+1\) or \(-1\). Enumerate complementary half-subsets by their integer sums, joining only sums that meet that exact equation. Finally apply the path transfer to compute both actual heights. This is a finite membership algorithm for every fixed integer target in this family. The supplied implementation specializes its integer bounds to \(16\le B\le16385\).

| Perfect midpoint | All transitive exteriors | Universally gain-preserving reflected pairs |
|---:|---|---|
| 28 | attained, \(27\leftrightarrow29\) | consecutive surrounding midpoints 26 and 30 |
| 496 | attained, \(495\leftrightarrow497\) | consecutive surrounding midpoints 382 and 502 |
| 8128 | consecutive surrounding midpoints 8124 and 8130 | consecutive surrounding midpoints 8064 and 8212 |

An unrestricted positive witness is encoded by exterior length and the two masks read with bit zero first: for 28 take \((4,10,1)\); for 496 take \((7,92,3)\). For the nearby exact reflected midpoint 8064 take \((9,75,165)\). These orientations give the smaller height with the first port beating the second. The first two perfect numbers in the table illustrate why universal gain preservation needs an additional placement choice even when a transitive exterior suffices. The exclusion at 8128 eliminates the entire transitive-exterior approach for that target.

Run the [reflected search](central_seeds.py) and the [unrestricted search](central_all.cpp) from this directory. Both give the complete spectra up to 8,300; the unrestricted output lists one witness per midpoint. The regression counts include the small crossing at two. The unrestricted degree-57 problem and the existence of an exponent-61 unit crossing remain open.

~~~sh
python3 -B central_seeds.py --cap 8300
c++ -std=c++17 -O3 central_all.cpp -o /tmp/chanpak-central-all
/tmp/chanpak-central-all 8300
~~~


## Five exterior triangles are necessary and sufficient at 8128

**PROVED using a finite-exact exclusion with an all-orders bound.** For any tournament and any arc taking its Hamiltonian count from \(8127\) to \(8129\), delete the endpoints of that arc. The smallest possible number of directed triangles in the remaining tournament is **five**. The [twelve-site certificate](ARBITRARY.md) has exterior triangle supports
\[
       349,\quad 389,\quad 589,\quad 689,\quad 789 .
\]
Here \(349\) denotes \(\{3,4,9\}\), and similarly for the other four. All contain site nine. The exterior is an ordered sum of three singleton sites followed by a seven-site strong tournament. The [older optimal-order ten-site witness](../chanpak_support_birth_grammar_20261122/PERFECT-BIRTH-SEAMS.md) leaves sixteen triangles. The all-orders lower bound uses the following reduction.

**Step 1. Enumerating strong components.** Directed triangles stay inside a strong component. A strong tournament on \(k\ge3\) sites contains at least \(k-2\) cyclic triangles. Indeed its sorted outdegrees have first \(j<k\) sum at least \(\binom j2+1\), because every proper nonempty vertex set has an outgoing edge. The sequence obtained from \(0,1,\ldots,k-1\) by increasing the first entry and decreasing the last has these extremal prefix sums. It majorizes the actual degree sequence. By convexity it maximizes \(\sum_v\binom{d_v}2\), the number of transitive triples. Its increase in cyclic triples over the transitive order is \(k-2\). Thus with at most four triangles all nontrivial strong components have at most six sites. Order the components by dominance. Enumerating strong tournaments on three through six sites, then ordered lists of total triangle count at most four up to reversing every arc, gives the following list. Singletons may occur anywhere with any multiplicity.

| Total triangles | Nontrivial component orders in order, up to converse | Number of distinct ordered lists up to converse |
|---:|---|---:|
| 1 | \(3\) | 1 |
| 2 | \(4\), \(3+3\) | 2 |
| 3 | \(5\) (two types), \(4+3\), \(3+3+3\) | 4 |
| 4 | \(5\) (three types), \(6\) (three converse-orbits), \(5+3\) (two types), \(4+4\), \(4+3+3\), \(3+4+3\), \(3+3+3+3\) | 12 |

The [catalog generator](central_catalog.py) forms every labeled orientation on at most six sites, screens by strong degree prefixes and triangle count, identifies isomorphism orbits, and compares all allowed lists with the solver's actual input masks. Two distinct six-site classes with four triangles are converses, so that row contributes three single-component lists at size six.

**Step 2. Bounding all singleton padding.** Strip initial singleton sites that beat both ports and final singleton sites that lose to both. Let \(U,V\) be the two end components of the reduced exterior. Some port beats a site of \(U\), and some port loses to a site of \(V\). If a nontrivial end component prevents this, it is an ordered factor in both endpoint tournaments. Its odd height is at least three and cannot divide two. Any inversion across distinct components, from a port beating \(u\in U_0\) to losing against \(v\in V_0\) later, allows every even subset of intervening sites in the complete intermediate components. On each nonempty selected subset take a Hamiltonian path, then join paths in component order to produce an odd cycle through the port and \(u,v\). Thirteen intervening sites would force height at least \(1+2^{13}=8193\). Thus there are at most twelve.

If one port makes such an inversion across the end components, \(n\le12+|U|+|V|\). Otherwise the end columns at a chosen initial and final site are the same mixed column, say \(10\). The forced shared directed square supplies a site with column \(01\). If that site is in a third component \(C\), applying the intervening bound to both sides gives
\[
                         n\le24+|U|+|C|+|V|.
\]
If it lies in either end component the shorter bound applies. An exterior consisting of a single component is already bounded. Consequently for every row of the catalog one need examine orders only through 24 plus the three largest component sizes, supplementing the list with ones as necessary. Across the nineteen cases the bounds range from 29 to 34.

**Step 3. A sharper inversion test from disjoint packings.** Put
\[
                       Z(C)=\sum_{S\subseteq C}H(S)H(C-S),\qquad H(\varnothing)=1 .
\]
For each complete intermediate component \(C\), choose a path on \(S\) to lie on the cycle through the port, and a packing on its complement. Outside components contribute their full path counts. In the two end components, pack all sites except the chosen endpoint. When there is an intermediate component, the even-size restriction on the union of the selected subsets divides the total mass by exactly two. Indeed in the square-free ring the generating function of \(H(S)\) is a product of \(1+x_v\) over singleton sites and \(1+2x_D\) over directed odd cycles \(D\). Each factor is carried to its inverse by \(x_v\mapsto-x_v\); hence
\[
                     \sum_{S\subseteq C}(-1)^{|S|}H(S)H(C-S)=0
\]
for every nonempty \(C\). The factor two of the marked odd cycle cancels the half. This yields the following lower bound for each endpoint height when an inversion crosses components \(B_i,B_j\), \(i<j\):
\[
 H(W)+
 \min_{u\in B_i}H(B_i-u)\min_{v\in B_j}H(B_j-v)
 \prod_{\ell<i\ \mathrm{or}\ \ell>j}H(B_\ell)
 \prod_{i<\ell<j} Z(B_\ell).
\]
For adjacent components multiply the second summand by two. The independent packings counted by \(H(W)\) use neither port. In the other summand the distinguished cycle through the port and its two designated sites recovers each interior path, so the indicated constructions carry their full multiplicities. For a singleton \(Z=2\); for a cyclic triangle \(Z=12\); for a strong four-site component \(Z=32\).

**Step 4. Exhausting the two endpoint patterns.** For each bounded ordered sum in Step 2, the [block solver](central_triangle.cpp) first tests which pairs of components can contain the required inversions. If the two end components cannot do so, name the port beating some first-component site \(a\) and the port losing to some last-component site \(b\). A possible \(01\) site must then be reachable under both inversion bounds in Step 3. The bounds fix a suffix of the outgoing mask of \(a\) to ones and a prefix of that of \(b\) to zeroes. If inversions across the end components are possible, start with all masks. In both cases implement the integral subset-sum rule for the second port. The positive coefficients are affine in the first port bits by the two-fragment identity, so evaluations at zero and single bits determine them for every first port. The one-port height \(H(W+a)\) is quadratic by the path insertion argument; its singleton and pair evaluations permit an additional exact lower filter. If both ports see a three-site cyclic component uniformly, its order-three rotation acts freely on spanning paths and excludes the target immediately.

For the surviving masks compute both heights. In each component enumerate its ordered partitions into three directed paths with empties allowed. The first and last sites of each nonempty piece give its boundary tests in the global three-run transfer. For a cyclic triangle there are 33 such local assignments. The same computation, as a positive control, evaluates the seven-site block of the twelve-site witness and returns \(8127,8129\). The full search returns no hits with one through four exterior triangles. The separate transitive-exterior search above handles zero. Together with the attaining witness these exhaust the minimum.

**Secondary minimum in total order.** Among the crossings with exactly five exterior cyclic triangles, the minimum tournament order is **twelve**. To prove the lower bound, the same strong score-prefix inequality limits the components to seven sites. Enumerate all nondecreasing score sequences of each size at most seven having the required triangle bound, and realize each by assigning a vertex its remaining outgoing degree on the later vertices. Isomorphism of two realizations in sorted score order preserves the degree cells. This gives 26 nontrivial strong types with at most five triangles. Enumerate ordered lists of those types of total triangle count exactly five and total order at most nine, including every singleton placement that survives the same padding reduction. There are respectively \(1,7,15,21,33\) component lists eligible at exterior orders \(5,6,7,8,9\); smaller orders admit none. The transfer and two-port solver finds no crossings in this universe. Ordered singleton padding could only produce a crossing already seen at a smaller order. The twelve-site witness gives the upper bound. Thus the unrestricted order-ten optimum and the five-triangle optimum first appear at different orders. [Secondary-order replay](central_joint_order.py)

Run the following from this directory. An optional last argument to the catalog driver sets the number of concurrently tested component lists.

~~~sh
c++ -std=c++17 -O3 central_triangle.cpp -o /tmp/chanpak-central-triangle
python3 -B central_catalog.py /tmp/chanpak-central-triangle
python3 -B central_joint_order.py /tmp/chanpak-central-triangle
~~~

