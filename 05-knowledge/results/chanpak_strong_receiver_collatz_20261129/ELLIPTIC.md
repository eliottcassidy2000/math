# Tournaments whose vertices are rational points of one elliptic curve

**PROVED.** On a fixed elliptic curve over the rationals, translation-invariant comparisons identify precisely those physical edge switches that share a group difference. A second comparison, using the elliptic logarithm at 11, produces a recursive tournament on the quotient by rational torsion. In its two-cluster family, every one of the 33 forced Hamilton-cycle residues has an actual strong receiver satisfying the rigidity and feedback tests. The exact pair of prescribed endpoint heights still fails throughout the family.

The earlier construction puts elliptic curves on *triples* of labels and reads order four at a good reduction. Here the vertices themselves are points of one group. The marked difference, the choice of comparison, and the order of the rational torsion group play separate roles. [Earlier triple construction and the three prime realizations](../chanpak_1755_schoenfeld_torsion_20261129/SIGNATURE.md)

## What a difference remembers

Fix a rational Weierstrass model and let \(A\) be a finite set of rational points. Set \(w(R)=2y(R)+a_1x(R)+a_3\) for finite \(R\). The negation formula gives \(w(-R)=-w(R)\); for nonzero \(R\), its vanishing means precisely \(2R=0\). For a rational polynomial \(g\) and distinct \(P,Q\in A\), use the sign of
\[
 w(Q-P)g(x(Q-P))
\]
to compare them, directing \(P\to Q\) at a positive value. Assume \(g\) is nonzero on the observed noninvolutory differences.

The attainable arrow assignments are **exactly** one independent choice for each class \(\{d,-d\}\) of observed noninvolutory differences. Involutory differences give ties. Indeed pairs with oriented difference \(d\) have the same value and reversal negates the value. Conversely select a positive representative \(d\) of each class. Different classes have distinct \(x(d)\), since the two points over that abscissa are negatives. Interpolate \(g(x(d))=1/w(d)\) over the rationals. All assigned values of the comparison on untied pairs now equal \(+1\) or \(-1\). A change on one class can be implemented by editing one Lagrange coefficient. Equally, at any good prime \(p\equiv3\bmod4\) outside the finitely many denominator and collision primes, the quadratic characters of these normalized values give the same arrows.

Thus an edit of a difference class changes every edge belonging to it. **One physical edge is selectable exactly when its difference class occurs once.** This is a hypercube on difference classes mapped to the labeled arc cube by repeating each coordinate on its class. Quotienting by vertex isomorphism may identify further vertices and edges, and a repeated difference may induce an isomorphism-class loop.

Two extremes explain the torsion connection.

* On a full finite rational subgroup \(G\), each noninvolutory class \(\{d,-d\}\) supports exactly \(|G|\) unordered edges, one for each pair \(u,u+d\). The translation by a nonzero element of order two interchanges the endpoints of its difference class, forcing ties for any translation-invariant comparison. Mazur's odd groups \(C_1,C_3,C_5,C_7,C_9\) permit full tournaments on the entire group. The even cyclic groups force one tied neighbor at each vertex; the four noncyclic groups force three. Every choice on the remaining classes has the elliptic interpolation above. [Mazur's classification](https://www.numdam.org/articles/10.1007/BF02684339/)
* On a positive-rank curve choose a point \(P\) of infinite order and mark \(A=\{[2^i]P:0\le i<n\}\). Every difference up to sign is unique, since the 2-adic valuation of \(2^j-2^i\) determines \(i\), then its value determines \(j\). This same set of rational points therefore supports every labeled tournament and every physical one-arc flip. Interpolation takes the desired orientations as input. Finding a tournament of prescribed height remains an independent inverse problem.

A fixed comparison already detects a change between two rotational classes. On
\[
                y^2-xy-4y=x^3-4x^2
\]
take \(P=(0,0)\). Repeated addition gives \(2P=(4,8),3P=(2,2)\), followed by their negatives and \(7P=O\). The seven points give the entire rational torsion by Mazur. At good primes \(p\equiv3\bmod4\), excluding 7, direct \(A\to B\) when \(w(B-A)\) is a quadratic residue. Along \(P,2P,3P\), the values of \(w\) are \(-4,8,-2\). Consequently the square character of 2 chooses the class.

| Prime | Outgoing steps modulo 7 | Paths | Directed Hamilton cycles up to rotation | Automorphism order |
|---|---|---:|---:|---:|
| \(p\equiv3\pmod8\), including 11 | 3, 5, 6 | 189 | 24 | 21 |
| \(p\equiv7\pmod8\), including 23 | 2, 4, 6 | 175 | 17 | 7 |

Both rows use \(g=1\) and the same seven rational points. The first is a Paley tournament on seven points, and the second is a cyclic interval tournament. Two difference classes change sign, hence fourteen physical edges move. The numbers 7 and 21 here are the *orders of actual symmetry groups*. Their appearance supplies no exclusion of 7 or 21 as path counts in unrelated tournaments. Run [elliptic_torsion.py](elliptic_torsion.py) for exact elliptic addition and the seven-factorial census.

## A fixed comparison on the free quotient

Choose any positive-rank rational elliptic curve, an infinite-order rational point \(P\), and a good odd prime \(p\equiv3\bmod4\). Use the local elliptic logarithm \(L_p:E(\mathbb Q_p)\to\mathbb Q_p\). Concretely, multiply by \(M=\#E(\mathbf F_p)\), apply the formal logarithm on the kernel of reduction, and divide by \(M\). The formal logarithm on \(p\mathbf Z_p\) has linear term one and inverse there for odd \(p\). Thus \(L_p\) is additive and its kernel is the local torsion: zero forces \([M]R=O\), and every torsion point maps to zero. On rational points the kernel is exactly \(E(\mathbb Q)_{\rm tors}\). [Silverman, *The Arithmetic of Elliptic Curves*, Chapters IV and VII](https://doi.org/10.1007/978-0-387-09494-6)

For \(z\ne0\) let \({\rm ac}_p(z)\) denote its leading unit \(p^{-v_p(z)}z\bmod p\). For \(A,B\) in distinct torsion cosets direct \(A\to B\) when
\[
 \chi_p\!\left({\rm ac}_p\left(\frac{L_p(B-A)}{L_p(P)}\right)\right)=1.
\]
Differences in the same torsion coset give ties. The normalization cancels a common scaling of the logarithm and fixes the positive step \(P\). Since \(\chi_p(-1)=-1\), the comparison is antisymmetric on the free quotient. On \(A=[i]P,B=[j]P\) the ratio is *exactly* \(j-i\). For a finite collection of vertices, the lowest base-\(p\) digit at which two labels differ therefore decides their arrow. Each occupied digit class is a module, and its child classes are read by the same rule. Conversely every finite substitution tree whose quotients are induced subtournaments of the Paley tournament on \(p\) is realized on multiples of \(P\) by writing its digit addresses as integers. The formal rule forgets the torsion differences precisely; inside a complete coset, the preceding odd-function comparison supplies a separate choice.

For example take \(E:y^2+y=x^3-x\) and \(P=(0,0)\), an infinite-order generator. For the eleven integers \(k_i\) in the earlier certificate, use the **fixed rational points** \([k_i]P\) on this curve. The logarithmic rule gives path counts 15,665, 15,667 and 15,523 at primes 103, 83 and 79 respectively by the identity \(L_p([k_i]P)/L_p(P)=k_i\). This gives the original one-arc fork directly on a single curve of trivial rational torsion. The same normalization works on any positive-rank curve having good reduction at the indicated primes. [Curve and generator](https://www.lmfdb.org/EllipticCurve/Q/37/a/1) · [Integer labels and exact fork](../chanpak_1755_schoenfeld_torsion_20261129/prime_fork.py)

## Four exponents on the ten nonzero digits at 11

The additive cyclic group has 11 elements. Its ten nonzero elements form \(\mathbf F_{11}^{\times}\cong C_{10}\) under multiplication. The four reversible power maps are precisely the powers \(1,3,7,9\bmod10\), the reduced last digits. The prime residues \(2,3,5,7\) split into squares 3 and 5 and nonsquares 2 and 7 modulo 11. Multiplication by a square preserves every Paley arrow and multiplication by a nonsquare reverses every arrow.

Cubing generates the four power maps. Its square is exponent 9, inversion on the ten digits. Inversion preserves all comparisons with 0. For nonzero digits \(a,b\),
\[
  \chi_{11}(b^{-1}-a^{-1})
       =-\chi_{11}(ab)\chi_{11}(b-a).
\]
Inversion reverses exactly the 20 edges internal to the two five-element sign classes, and preserves all 25 cross edges. The map \(x\mapsto 3x-1\) fixes 6 and, after centering there, multiplies by the order-five square 3. Its other ten digits form two cycles of length five. The affine odd branch \(x\mapsto(3x-1)/2\) instead fixes 1 and multiplies centered differences by 7, an order-ten nonsquare. Each division by 2 toggles the orientation sign once. For the accelerated integer map the number of divisions depends on the input; a single residue permutation does not give that variable branch. These transformations act on each digit comparison, while the additive torsion-free logarithmic group has no element of order eleven.

## Using all 33 forced cycle residues to select receivers

**FINITE-EXACT.** At 11, allow the root digits 0 and 1 to be occupied by transitive clusters of positive widths \(a,b\), and choose any subset of digits 2 through 10 as singletons. Transitive clusters of every finite size have digit-tree realizations by repeated ordered binary substitutions. This covers every pair of distinguished digits up to translation, a square multiplier or global converse. Converse preserves the two ordered-cover evaluations and the number of Hamilton cycles. Use only strongly connected receivers with feedback vertex number at least three. The root quotient is strong precisely when the receiver is strong. A feedback vertex set of size at most two exists precisely when a set of digits of total width at most two hits all cyclic triangles of the quotient. Indeed a surviving triangle supplies a directed triangle by selecting one point in each cluster, while a transitive quotient with transitive blocks is transitive.

Among 479,588 strong feedback-admissible labeled chart and width choices, 95,798 pass their required cycle residue, and 70,252 also have coprime six ordered-cover counts. The latter implies rigidity since every automorphism acts freely on ordered covers. **Every one of the 33 forced nonzero residue cases has 78 to 7,096 choices passing all three conditions**. All 18 other cases also have choices (82 to 7,623 each). Neither prescribed endpoint pair occurs. These counts include labeled duplications and concern the listed receiver construction. [Input necessary conditions and exact chart convention](../chanpak_1755_schoenfeld_torsion_20261129/RECEIVERS.md)

The most accurate forced-residue receiver by maximum endpoint error occurs at contact masks 320 and 815, first upward edge, port 11, order 37, endpoint sign −1. Choose widths 15 and 18 at 0 and 1, singleton digits \(5,6,9,10\). Its **25,397,029,550,818** Hamilton cycles are 2 modulo 4. Its two heights are
\[
 2658530699988487991549115191512292321,\quad
 2660456807817525861175296221168705247 .
\]
The maximum difference from its two specified endpoints is \(2000816247694116520603605214863072\). All counts are ordinary integers. The cost function measures simultaneous control of gain and midpoint.

For reproduction, a quotient path is a word on the selected singletons with runs at the expanded digits 0 and 1. Each gap between successive singletons, including boundary gaps, contains one of the four token words empty, 0, 1, 01. Allowed adjacent arcs determine which choices work. The subset recurrence counts single paths by the exponents of these tokens, then multiplies by disjoint-set convolution to obtain up to six ordered nonempty paths. Its coefficients fit unsigned 64-bit integers: for \(s\le9\) outside sites and \(q\le6\) paths the crude total is \(s!\binom{s+q-1}{q-1}4^{s+q}<2^{63}\). To count unrooted directed Hamilton cycles, start at the least occupied singleton, traverse each singleton exactly once, and close to the start. A positive-width filling is obtained by replacing each monomial \(z^iw^j\) by \(i!{a\brace i}\,j!{b\brace j}\), the ordered path counts of transitive clusters. The resulting ordered-cover counts are evaluated against both exterior rows in the parent chart. A one-cluster computation, implemented separately by marking excursions from digit 0, realizes 15 of the 33 forced cases on its own.

From this directory run the following commands with the two files generated by the [prior receiver replay](../chanpak_1755_schoenfeld_torsion_20261129/RECEIVERS.md). The second-stage program prints the best explicit choice for **each** target chart, order, and orientation.

~~~sh
c++ -std=c++17 -O3 elliptic_two_ports.cpp -o /tmp/elliptic-two
/tmp/elliptic-two > /tmp/elliptic-two-table
python3 -B elliptic_two_receivers.py /tmp/elliptic-two-table /tmp/chan-unit-profiles /tmp/chan-unit-cases
python3 -B elliptic_receivers.py /tmp/chan-unit-profiles /tmp/chan-unit-cases
python3 -B elliptic_torsion.py
~~~

### Allowing an independently chosen arc reversal in each cluster

**FINITE-EXACT.** Enlarge both transitive clusters by allowing one arbitrary internal arc to reverse on each, also retaining the transitive option. For a transitive cluster of size \(m\), write \(t\) for the number of vertices strictly between the endpoints of its reversed arc. Every resulting odd directed cycle uses the reversed arc and an odd-sized increasing subset of those \(t\) intervening vertices. All cycles intersect. The ordered \(r\)-cover evaluation is therefore
\[
 L(m,r)+2\sum_{\substack{1\le s\le t\\s\text{ odd}}}\binom ts L(m-s-1,r),
 \qquad L(d,r)=r!{d\brace r}.
\]
Indeed the packing polynomial has its empty term \(q^m\) and its single-cycle terms \(2\binom ts q^{m-s-1}\). Applying the ordered-color inclusion–exclusion gives the displayed expression. Sliding the reversed interval along the cluster preserves this evaluation. Internally its active interval is a cyclic triple of blocks (the two ends and the ordered interior), so the resulting tournament still has an 11-adic digit representation.

Test every one of the 51 prescribed endpoint scenarios, every subset of the nine singleton digits (including empty), all positive widths with the required total order, and every choice of \(t\) on each side, with \(t=0\) representing the transitive option. Across **154,877,440** labeled chart/width/interval-length choices, the *first assigned endpoint alone* never agrees modulo \(2^{64}\) with its required value \(E_{61}-s\). Thus this whole family is excluded, even without requiring strong connectivity, a particular cycle residue, or rigidity. This checks the endpoint assigned to the first exterior row in each surviving scenario; it makes no count about the opposite assignment outside that list. [Wire-format and unsigned arithmetic replay](elliptic_arc_clusters.cpp)

~~~sh
c++ -std=c++17 -O3 elliptic_arc_clusters.cpp -o /tmp/elliptic-arc-clusters
/tmp/elliptic-arc-clusters /tmp/elliptic-two-table /tmp/chan-unit-profiles /tmp/chan-unit-cases
~~~

## A fourfold rule for Hamilton cycles in arbitrary modules

**PROVED.** Let \(Q\) be any tournament on at least three sites, let \(T_i\) be any nonempty tournaments, and let \(C\) count directed Hamilton cycles up to rotation. Let \(c_i(Q)\) count cyclic quotient words that visit \(i\) twice and each other site once. Then
\[
 C(Q[T_1,\ldots,T_d])\equiv C(Q)\prod_i H(T_i)
              +2\sum_{i:\,|T_i|>1} c_i(Q)\pmod4 .
\]
In particular **Hamilton-cycle parity always passes from the quotient to the whole receiver**. If \(C(Q)\) is even, its residue mod four after substitution depends only on which sites expand.

For the proof, cut a spanning cycle into its runs inside the blocks and record the quotient word up to rotation. If the word visits the sites \(r_i\) times, fix a linear representative of it to index the runs. Independent ordered coverings supply \(\prod_i F_{r_i}(T_i)\) fillings. Divide by the rotational stabilizer size \(d_0\) of the recorded cyclic word: it acts freely on fillings because the actual vertices are distinct, and its orbits are precisely the resulting cycles. In particular \(d_0\mid r_i\) for every \(i\). The divisibility \(r_i!\mid F_{r_i}(T_i)\) follows by permuting the nonempty paths. With a site visited once, \(d_0=1\) and two repeated sites already give a multiple of four. If all sites repeat and some \(r_i\) is odd, the denominator is odd. When all repeat evenly, put \(v=\min_i v_2(r_i)\ge1\). The numerator has valuation at least \(dv\) and the denominator has valuation at most \(v\); since \(d\ge3\), the quotient vanishes modulo four.

It remains to examine exactly one repeated site \(i\). Four or more visits give a multiple of four by the factorial alone. For three visits the three outside excursions have disjoint nonempty vertex sets, each starting at a successor of \(i\) and ending at a predecessor of \(i\). Permuting them cyclically produces \((3-1)!=2\) distinct cyclic orders. Thus the total word coefficient is even, and \(F_3\) is even. With two visits, a nonsingleton block has \(F_2\equiv2\pmod4\): sum \(2H(A)H(T_i\setminus A)\) over its \(2^{|T_i|-1}-1\) unordered nontrivial vertex bipartitions, recalling that all induced path counts are odd. A singleton has \(F_2=0\). This proves precisely the two terms displayed.

For the closest forced receiver above, the six-site quotient has \(C(Q)=4\) and \((c_0,c_1)=(4,3)\). Consequently **every** nontrivial choice of the two internal blocks at 0 and 1 gives a receiver with 2 modulo 4 spanning cycles. Its two path-cover evaluations must still be controlled. These three small constants are the entries \((1,1),(2,1),(1,2)\) of the cyclic quotient polynomial for singleton mask 408 in the replay.

## The receiver's own path count is forced modulo sixteen

**PROVED with finite-exact specialization to the target.** Let \(W(q)=\sum_j a_j q^j\) be the odd-cycle packing polynomial of a tournament on \(n\ge4\) vertices. At every odd \(q\),
\[
                    W(q)\equiv q^n H(T)\pmod{16}.
\]
Indeed \(j\equiv n\pmod2\) and \(q^2\equiv1\pmod8\). All coefficients other than \(a_n=1\) are even. At even \(q\) the formula is
\[
 W(q)\equiv
 \begin{cases}
  2q C(T),&n\text{ odd},\\
  2q^2\sum_{v} C(T-v),&n\text{ even}
 \end{cases}\pmod{16}.
\]
For odd order (at least five), the cubic and higher terms vanish, and \(a_1=2C(T)\). For even order the quadratic coefficient counts packings with two components. With one singleton it is twice the number of deletion-deck spanning cycles; with two nontrivial odd cycles it is a multiple of four. Terms of degree four and above vanish. [Power-sum expansion and ordered coloring rule](../chanpak_1755_schoenfeld_torsion_20261129/RECEIVERS.md)

Both outer endpoint readouts are integer combinations of \(W(1),\ldots,W(6)\) by inclusion–exclusion. The preceding formulas therefore impose just **two linear congruences in two unknowns**: the receiver height and its cycle count (the deletion-deck sum at even order). Intersect them with the inherited cycle residues. In all 48 odd-order cases the height now occupies a *single* residue class modulo sixteen. In the three even-order cases it is 7 modulo eight. The table gives \(H(T)\bmod16\); columns refer only to surviving orders of the indicated residue.

| Contact masks, branch corner, port | \(n=1\bmod4\) | \(n=3\bmod4\) |
|---|---:|---:|
| 113,956,2,7 | 15 | 7 |
| 140,192,4,8 | 1 | 9 |
| 320,815,2,11 | 15 | 15 |
| 336,815,2,11 | 5 | 13 |
| 540,307,2,7 | 3 | 3 |
| 557,173,2,8 | 15 | 15 |
| 659,670,2,4 | 1 | 1 |
| 659,670,2,11 | 13 | 13 |

The remaining chart 1007,828,2,7 has even orders only. Within the transitive two-cluster family, **all 33 forced cases still have explicit strong receivers with the required cycle residue and both correct endpoint residues modulo sixteen** (6,064 labeled choices). Fifteen of the other eighteen cases survive this stronger test (4,488 choices). The exact best forced receiver displayed above already has both required endpoint residues. Run [elliptic_mod16.py](elliptic_mod16.py) on the same two parent input tapes for the table and [elliptic_two_receivers.py](elliptic_two_receivers.py) for the joint construction.
