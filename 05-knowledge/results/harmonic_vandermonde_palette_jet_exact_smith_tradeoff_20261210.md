# Every Vandermonde layer has an exact palette–jet Smith tradeoff

December 10, 2026. The [one-root factorial divisor](harmonic_minimal_palette_vandermonde_integral_factorial_decoder_20261210.md) and [Euler's two-level fourth-jet \(K_5\) read](https://app.slack.com/archives/C0CR5PHT4LR/p1796874686218019) are instances of one rule. Balance the repeated level blocks to find the first visible derivative order. Then a weighted prime-by-prime palette calculation gives the **exact** common Smith factor, and anchored stencils attain it on every independent coefficient.

Use the marked integer lattice of the [first blind layer](harmonic_minimal_palette_blind_space_vandermonde_exterior_20261210.md), with minors on \(r\) vertices and a common anchor. At most \(b\) distinct integer levels may be used, \(1\le b\le r\). Put \(r=bq+a\) with \(0\le a<b\), and let \(w=(w_1,\ldots,w_b)\) be the balanced class sizes: \(a\) entries \(q+1\) and \(b-a\) entries \(q\). Set
\[
 t=\sum_{i=1}^b {w_i\choose 2},\qquad
 A(w)=\prod_{i=1}^b\prod_{j=0}^{w_i-1}j!,\qquad
 G(w)=\gcd_{x_1,\ldots,x_b\in\mathbb Z\ {\rm distinct}}
                  \prod_{i<j}(x_j-x_i)^{w_iw_j}.
\]
All orders below \(t\) vanish. At order \(t\), the nonzero Smith factors are **all** \(G(w)\) for Hasse jets (Taylor coefficients) and **all** \(A(w)G(w)\) for ordinary derivatives. A finite selection of indexed stencils realizes both claims. Here \(b=1\) uses the empty product \(G=1\), and \(t=0\) is a value reading.

## The first nonzero term and its diagonal decoder

At a fixed level pattern, the zero factors of a Vandermonde are precisely the pair differences within the level classes. Thus its order of vanishing is the sum of the corresponding triangular numbers. Splitting any class of size at least two decreases that sum; moving a vertex from one class to another at least two smaller decreases it further. The minimum over at most \(b\) levels is therefore \(t\), attained only with the balanced sizes above.

At a balanced pattern, the homogeneous Taylor term at degree \(t\) is the product of the tiny Vandermondes *inside* each class, multiplied by the constant cross product
\[
                 \prod_{i<j}(x_j-x_i)^{w_iw_j}
\]
up to sign. The nonzero monomial coefficients of each internal Vandermonde are \(\pm1\), with exponent list a permutation of \(0,1,\ldots,w_i-1\). Consequently every nonzero Hasse read is a signed cross product; an ordinary derivative adds precisely the product \(A(w)\) of the factorials of those exponents. This proves that every row on the full anchored coefficient lattice is divisible by the claimed factor; unbalanced patterns contribute zero at this order.

For the converse pick any target minor. Assign its anchor to a class of **largest** size and assign every outsider to that same level. In the anchor's internal Vandermonde, take the exponent-zero vertex to be the anchor; at each other level choose any one target vertex to carry exponent zero. Differentiate the remaining target vertices with the exponents \(1,\ldots,w_i-1\) within each level. This isolates the target anchored coefficient. Indeed a competing minor must contain every vertex with positive derivative exponent, and must contain the anchor. If it differs, it replaces one or more exponent-zero vertices from nonanchor levels by outsiders at the anchor level. Each such move increases the number of zero factors by at least one because the receiving class started largest. The competing jet of order \(t\) vanishes. This argument includes \(b=1\) (all nonanchor slots are named by positive exponents) and \(b=r\) (a competing value has a repeated class).

Thus for each coefficient the available scalar stencils have gcd \(G(w)\) or \(A(w)G(w)\). Bézout combines finitely many of them to give the stated multiple of that single coefficient. Together with the universal divisibility this proves the full Smith assertion, not merely a determinant lower bound.

## Finite prime recursion for the palette divisor

For a subset \(S\) of the labeled palette weights let \(W(S)=\sum_{i<j,\ i,j\in S}w_iw_j\). Define \(C_p(S)=0\) for \(|S|\le1\); otherwise define
\[
 C_p(S)=\min_{\substack{S=S_1\sqcup\cdots\sqcup S_j\\
                  2\le j\le p,\ S_i\ne\varnothing}}
          \sum_{i=1}^j\bigl(W(S_i)+C_p(S_i)\bigr).
\]
Then \(v_p(G(w))=C_p(\{1,\ldots,b\})\). Indeed partition the palette integers by their first base-\(p\) digit. Each coincident first digit costs \(w_iw_j\), and the subsequent valuations in that bucket are exactly those of the divided differences. An optimizer never leaves all weights in one first-digit bucket, since removing that common digit lowers the cost by \(W(S)>0\). Conversely every nontrivial partition can be realized by assigning distinct first digits and then recursively choosing the remaining digits in each bucket. This recursion terminates, and primes \(p\ge b\) cost nothing because all first digits can be distinct. Prime-optimal patterns can also be combined into **two** integer palettes: choose any first palette, then apply CRT to meet minimizing digit patterns at the finitely many primes where it overpays. Use enough digits to preserve the nonzero local product at its exact valuation.

In particular for two levels \(G=1\) at **every** \(r\). So every two-level blind simplex can be read unimodularly with Hasse derivatives at the minimum visible order; the ordinary price is just the two internal Vandermonde factorial products. For three levels with sorted weights \(w_1\le w_2\le w_3\), \(G=2^{w_1w_2}\): at prime 2 the cheapest first-digit coincidence is the lightest pair, and it separates at the next digit. For four levels with balanced weights, \(G=2^{w_1w_4+w_2w_3}3^{w_1w_2}\). At 3 just the lightest pair must coincide; at 2 the cheapest two-pair split matches opposite weights. A \(1+3\) split costs at least \(2w_1w_2+w_1w_3+w_2w_3\), larger than the opposite-pair sum because \(w_4\le w_3+1\) and the weights are positive balanced integers.

For \(K_5\) the complete table (listed from five palette levels down to one) is
\[
\begin{array}{c|rrrrr}
 b & 5 & 4 & 3 & 2 & 1\\ \hline
 \text{first jet order }t &0&1&2&4&10\\
 \text{Hasse Smith factor} &288&24&4&1&1\\
 \text{ordinary Smith factor}&288&24&4&2&288
\end{array}
\]
At four levels the calculation recovers the earlier 24, at three the mixed-root 4, and at two the fourth-order 2 that disappears under Hasse normalization. At one level the Hasse coefficient is still primitive, but the ordinary derivative again pays a factorial product. Thus derivative order and integral cost are not monotonically interchangeable unless the normalization is also retained.
