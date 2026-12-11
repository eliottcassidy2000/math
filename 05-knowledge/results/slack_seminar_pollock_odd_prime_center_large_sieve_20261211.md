# Odd primes force a k log k span for many Pollock field charts

December 11, 2026. Extend [Hadamard's exact dyadic center filter](hadamard_pollock_center_24_wedge_five_chart_obstruction_20261211.md). In the maximal Pollock cusp write \(C^2-16j^2=3D\) for odd center \(C\) and squarefree field radicand \(D\). The odd primes supply a second sieve. **Uniformly in \(D\) and the interval location**, an interval of length \(L\to\infty\) contains at most
\[
 \left(\frac{7}{36}+o(1)\right)\frac{L}{\log L}
\]
possible centers of this form. Hence \(k\) non-swap charts force center span at least \((36/7-o(1))k\log k\) as \(k\to\infty\). In the bounded normalized cusp deficit regime, first take the height to infinity for each fixed \(k\). The resulting necessary leading deficit coefficient for \(k\) charts grows at least as \((\sqrt{54/7}-o(1))\sqrt{k\log k}\), instead of merely a constant times \(\sqrt k\). This is an obstruction, not an attainment claim.

## An excluded residue at every prime at least five

At an odd prime \(\ell\ge5\) not dividing \(D\), \(C^2-3D\) takes a nonsquare value for at least one residue of \(C\bmod\ell\). Indeed \(\sum_{C\bmod\ell}\chi(C^2-a)=-1\) for \(a\ne0\), by counting \((C-y)(C+y)=a\); there are at most two zeros. If \(\ell\mid D\), squarefreeness implies that \(C\equiv0\bmod\ell\) is impossible: \(C^2-3D\) would have valuation one. Thus the set avoids at least one residue class at every \(\ell\ge5\), even when the radicand has many small prime factors.

Here is the uniform bound for a set \(S\) of integers in an interval of length \(L\) with that avoidance property. For each relevant prime choose a forbidden residue \(r_\ell\). For a squarefree \(q\) prime to six, let
\[
 g_q(n)=\prod_{\ell\mid q}\bigl({\bf1}_{n\equiv r_\ell(\ell)}-1/\ell\bigr).
\]
Its Fourier expansion uses only primitive characters \(e(an/q)\), each coefficient of absolute value \(1/q\), by CRT. Its value on \(S\) is \(\mu(q)/q\). Cauchy–Schwarz therefore forces
\[
 \sum_{(a,q)=1}\left|\sum_{n\in S}e(an/q)\right|^2
 \ge |S|^2/\varphi(q).
\]
Apply the [Montgomery–Vaughan large sieve](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) over \(q\le Q\). Its right-hand side is \((L+O(Q^2+1))|S|\), uniformly in the interval location. The elementary denominator estimate is
\[
 \sum_{\substack{q\le Q\\(q,6)=1}}\frac{\mu^2(q)}{\varphi(q)}
     =\frac13\log Q+O(1).
\]
For example, convolve the restricted harmonic series with the Euler product whose local factor at \(\ell\ge5\) is \(1+(\ell^{-s}-\ell^{-2s})/(\ell(\ell-1))\). Its coefficient absolute sum and logarithmic moment converge, and its sum at zero is 1. The harmonic sum over integers prime to six has leading coefficient \(1/3\), giving the assertion. Taking \(Q=\sqrt L/\log L\) proves \(|S|\le(6+o(1))L/\log L\), with no dependence on the chosen residues.

The same bound applies on any arithmetic progression with fixed step divisible only by 2 and 3: after rescaling, every larger prime still has a forbidden residue. Its length is now \(L\) divided by the step, and its logarithm is asymptotic to \(\log L\) for fixed step.

## The 2- and 3-adic prefactor

At 2, Hadamard's complete filter gives measure \(1/24\), and for each fixed depth it admits a union of residue classes of measure \(1/24+o_{\rm depth}(1)\) covering every candidate, uniformly in the squarefree radicand of the maximal cusp. These include the possible exact zero offset, harmless for an upper bound.

At 3, if \(3\nmid D\), a candidate \(C\) must be a unit, of measure \(2/3\); every such unit makes \(C^2-3D\) a unit square in \(\mathbb Z_3\). If \(D=3D'\), with \(3\nmid D'\), unit \(C\) still qualify. For \(C=3c\) the additional condition is \(c^2-D'\) square in \(\mathbb Z_3\). When \(D'\equiv2\bmod3\) this holds precisely for \(c\equiv0\bmod3\), yielding total measure \(7/9\). When \(D'\equiv1\bmod3\), it holds only near the two unit roots of \(D'\); around either root the valuation must be positive even and the unit part must have the correct sign. Their total measure in the \(c\)-coordinate is
\[
 2\cdot\tfrac12(1-1/3)\sum_{m\ge1}3^{-2m}=1/12.
\]
The total \(C\)-measure is \(2/3+1/36=25/36\). These statements are for the local square test; using it as a necessary condition cannot exclude any true chart. Finite residue covers have an extra \(O(3^{-a})\) at depth \(a\) from the small root neighborhoods.

Apply the large sieve separately in each CRT residue class of the finite 2- and 3-adic covers, then let the cover depths grow **after** the interval limit. The upper coefficient is \(6(1/24)(7/9)=7/36\) uniformly. The dyadic/triadic depths are fixed when taking the sieve limit, so the rescaling of the interval introduces no uncontrolled logarithm. In a fixed \(k\)-chart near-extremal strip the centers are \(3N+O(\sqrt N)\) and their span \(L\) gives
\(16(j_{\max}^2-j_{\min}^2)=L(6N+O(\sqrt N))\), ordering by center. The shallow-cusp inequality \(3N^2-D\ge 2|j|N-O(N)\) supplies the factor \(\sqrt{3L/2}\). This proves the stated obstruction.

## The four-chart Pell floor has more verified points, not yet infinitude

For the separate [four-chart Pell gate](shannon_pollock_four_chart_fibonacci_squarefree_20261211.md), the exponent \(n=13\) of \(9+4\sqrt5\) gives \(t=4472197161895732\equiv1\bmod3\), with four squarefree atoms
\[
2t-3,\quad 2t-1,\quad (2t+1)/3,\quad 2t+3 .
\]
Their factorizations, in that order, are
\[
\begin{aligned}
 &2789\cdot59369\cdot54018521,\\
 &37\cdot47\cdot113\cdot1601\cdot3041\cdot9349,\\
 &3\cdot5\cdot7\cdot11\cdot41\cdot2161\cdot29134601,\\
 &73\cdot149\cdot2221\cdot370248451 .
\end{aligned}
\]
Every displayed prime is verified by trial division to its square root, and the lists are disjoint. Unlike the small example at \(t=4\), the four centers in this range give four distinct unordered factor pairs. For any finite prime cutoff the Pell transition matrix has determinant one modulo \(3\prod_{\ell\le P}\ell^2\), so an entire exponent progression through this tested point retains all those local squarefree conditions, including the divided atom at 3. This does not control the unbounded prime-square tail and does not prove sharp four-chart attainment infinitely often.
