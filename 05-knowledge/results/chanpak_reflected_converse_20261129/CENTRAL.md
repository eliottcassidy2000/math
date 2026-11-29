# Choosing a reflected shell and bounding the search over every spine

**PROVED.** On a transitive exterior, a central pair whose gain varies under reflection admits at most two effective reflected words for any prescribed gain. For the neutral seed \(001,010\), the two words giving a gain of two are \(10\) and \(11\). They cross the exact midpoints **340** and **1286**. For pairs whose gain survives every reflection, the allowed differences are exactly antisymmetric under reversing the exterior. A single central bit then permits a binary carry realizing arbitrarily many shared directed squares.

**FINITE-EXACT with an all-orders bound.** Among all pairs of ports on a transitive exterior of any size, there are 723 distinct unit-crossing midpoints at most 8,300. These include the perfect numbers 28 and 496. The nearest attainable midpoints on either side of 8,128 are 8,124 and 8,130. Consequently an arc taking 8,127 Hamiltonian paths to 8,129, if it exists, must leave a directed triangle after its two endpoints are deleted. The subclass whose gain survives every reflected shell attains 63 midpoints up to 8,300 and misses each of 28, 496 and 8,128.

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

