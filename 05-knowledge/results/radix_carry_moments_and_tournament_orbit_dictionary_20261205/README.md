# A dictionary of radix carries and self-converse tournament families

## The tournament side: odd partitions and divisor squares

Extend the [seven-vertex twisted count](https://github.com/eliottcassidy2000/math/commit/d7f84cb885e85e4dadc50f358c4b8d9318ed2997). At \(n=2k+\epsilon\), \(\epsilon\in\{0,1\}\), the possible vertex cycle lengths of a converse-witness permutation are \(2a_i\) with every \(a_i\) odd, plus exactly \(\epsilon\) fixed vertices. No automorphism has even order, so \(g^2\) has odd order. An odd nontrivial vertex cycle is impossible by applying its odd length, and two fixed vertices would force an arc to reverse in place. Conversely each listed cycle pattern supports such tournaments: even-length unordered edge orbits return with endpoints in place, and the only odd-length ones are the antipodal orbits inside a \(2a_i\)-cycle and return with endpoints swapped.

Thus the data are an odd partition \(\lambda=(a_i)\vdash k\), multiplicities \(m_a\), and divisible-part counts \(N_d=\#\{i:d\mid a_i\}\). The exponent of two in the labeled fixed count is
\[
O(\lambda)=\sum_i a_i+2\sum_{i<j}\gcd(a_i,a_j)+\epsilon N_1
=\sum_{d\ge1}\varphi(d)N_d^2+\epsilon N_1 .
\]
The first expression counts within-cycle distances, cross-cycle edge orbits and edges to an optional singleton. The second uses \(\gcd(x,y)=\sum_{d\mid x,y}\varphi(d)\) and absorbs the diagonal into the sum. Twisted Burnside gives the classical count in this divisor-square form:
\[
S_{2k+\epsilon}=\sum_{\lambda\vdash k,\ \lambda\ \mathrm{odd}}
\frac{2^{O(\lambda)}}{\prod_a (2a)^{m_a}m_a!}.
\]
Compare the [classical self-converse table](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/ED7BC2A1F6FF2D7F31547D771CE69B80/S000843950005743Xa.pdf/div-class-title-self-converse-tournaments-div.pdf#page=3). Exact replay through \(n=16\) starts
\(1,1,2,2,8,12,88,176,2752,8784,279968,1492288\) at \(n=1\).

A useful asymptotic comparison isolates where larger packets first matter. The all-transpositions term is \(T_k=2^{k(k+\epsilon)}/(2^k k!)\), and the first correction, from replacing three 2-cycles by a 6-cycle, is
\[
S_{2k+\epsilon}/T_k
=1+\tfrac43(k)_3\,2^{-4k+6-2\epsilon}+O(k^6 2^{-5k}) .
\]
Proof: for other partitions put \(j=k-N_1\) (positive even). Then \(u\), the number of parts greater than one, satisfies \(u\le j/2\) and \(\sum_{d\ge2}\varphi(d)N_d=j\). Always \(O\le N_1(k+\epsilon)\); also \(O\le(k-j)^2+j^2/2+\epsilon(k-j)\). For \(4\le j\le k/2\), the lost exponent is at least \(5kj/4\); for larger \(j\) it is more than \(k^2/2\). The weight ratio from denominators is at most \(2^j k^{3j/2}\) (discard other factors and use \(m_1\ge k-3j/2\)), and there are at most \(2^{j/2}\) partitions of the compressed excess \(j/2\). The resulting geometric sum bounds the remainder. At order 7, \(k=3\) admits just two packet types, giving exactly the two terms that produce 88.

For the fixed-spine tiling ensemble the number of mirror pairs is \(r=(k-1)^2\) at order \(2k\), and \(r=k(k-1)\) at order \(2k+1\). Its reciprocal geometric phase mean \(4^r\) equals the labeled footprint \(2^{k(k+\epsilon)}\) of the all-transpositions sector at just order 7 for \(n\ge3\): the odd quadratic equality gives \(k=3\), while even \(k^2=2(k-1)^2\) is impossible at positive integral \(k\).

## The radix side: the first carry is an exact reconstruction probe

Use the real mirror vector \(D\) from the [blue/black model](https://github.com/eliottcassidy2000/math/commit/41f16cbeb2be2100bd6a1aeac81815919773a395), but encode it with any integer base \(b\ge2\), \(s_b=\sum_{j=0}^{r-1}b^j D_j\). Each \(D_j\) is the difference of fair binary bits. For every \(b\), \(s_b=0\) precisely on blue, since the highest nonzero place dominates the sum of the lower places. Its phase factor is \(\chi_b(t)=\prod_{j<r}\cos^2(b^j t/2)\). Thus the arithmetic mean of \(\chi_b\) remains \(2^{-r}\), and the geometric mean remains \(4^{-r}\) for all bases. At \(b=2\) the full signed marks need not be injective; at \(b\ge3\) they are.

For positive integer \(q\), the phase moment \(\langle\chi_b^q\rangle\) is exactly the probability that two independently sampled sums of \(q\) binary words (read in base \(b\)) agree. A difference digit \(d\) has probability \(c_q(d)=4^{-q}\binom{2q}{q+d}\) for \(-q\le d\le q\). With initial and final carry zero, allowable integer carries satisfy
\[
\gamma_{j+1}=(\gamma_j+d_j)/b,\qquad |\gamma_j|\le q/(b-1).
\]
The moment is exactly the \(00\) entry of the \(r\)-th power of the matrix \(C_{xy}=c_q(by-x)\) on this finite set. If \(q<b\), no nonzero carry can leave zero and
\[
\langle\chi_b^q\rangle=\left(4^{-q}\binom{2q}{q}\right)^r.
\]
If \(q\ge b\) and \(r\ge2\), the carry word \(b,-1,0,\ldots\) contributes positive mass besides the all-zero word, so the inequality is strict. The base is thus **recoverable from the first moment that exceeds the no-carry law**, even though the blue count and geometric mean never see it. The first tournament order with enough mirror pairs for this test is five. At the first carry \(q=b\), only states \(0,\pm1\) are reachable even for \(b=2\), and identifying the two reflected nonzero states gives the two-state matrix
\[
\begin{pmatrix}c_b(0)&2c_b(b)\\c_b(1)&c_b(b-1)\end{pmatrix}.
\]
For example at order five (\(r=2\)) the second phase moment is \(11/64\) in base two and \(9/64\) in every base at least three, while the arithmetic and geometric means remain \(1/4,1/16\). This is a carry distinction on the same board, not a new tournament class count.

## Narcissistic fixed points: a different finite quotient

For radix \(b\) and length \(k\), use the digit histogram \(c_0,\ldots,c_{b-1}\), \(\sum_d c_d=k\). It determines one candidate \(N(c)=\sum_d c_d d^k\). Keep the candidate only if it has length \(k\) in base \(b\) and exactly histogram \(c\). This is a quotient-plus-replay test, analogous in method to preserving a tournament orbit and checking its marked lifts; the group action and condition are different. The finite cutoff is \(k(b-1)^k\ge b^{k-1}\). All shorter lengths can be checked by recursively allocating the \(k\) units to the \(b\) histogram cells, using exact integers.

Independent exhaustive positives by base: 2:1, 3:5, 4:11, 5:17, 6:30; the classical base-ten catalog gives 88 positives ([Winter table](https://oeis.org/A005188)). In bases 2 through 6 the last actual lengths are respectively 1,3,4,14,18. For example base five has exactly four one-digit positives and counts \(2,2,3,3,1,1,1\) at lengths \(2,3,4,6,9,13,14\). Thus there is no base-independent 88 fixed-point law, and the 88 tournament classes are unchanged by radix recoding.

## Dictionary

- **Blue fixed condition:** vanishing mirror-difference vector; zero Fourier mode; preserved by all the tested radix readings.
- **Black distinctions:** nonzero marks; higher moments detect additive carries and joint structure invisible to mean or color count.
- **Converse-fixed isomorphism class:** a twisted relabeling orbit; subdivide by odd cycle partitions; divisor-square form records pair interactions.
- **Digit-power fixed point:** histogram proposal plus exact carry-sensitive replay in the chosen base, not a label symmetry.
- **Euler/prime product:** independence of local factors; a sum over full words or integers can be recovered by multiplying factors only after deciding which carry, divisibility, or cross-cycle interactions survive. Here the Euler divisor identity occurs literally in the square form for \(O\); the carry transfer matrix is the corresponding mechanism when digit slots cannot be treated independently.
