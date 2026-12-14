# Exact free-site budget for every Frobenius degree

The [reflected-semigroup theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/a44c5f4a61e399ff96ad205ef9fe86635158d889/cards/marked-ray-escape/frobenius-support-largest-prime.md) now works once \(q\) reaches the largest prime factor of the degree. Below that bound there can be residue holes *through the entire interior*. Nevertheless there is a simple exact saturation budget for every field, and an exact support formula for degrees with two prime factors.

Let \(D=\prod_{j=1}^r p_j^{a_j}\), \(p_1<\cdots<p_r\), \(D_0=1\), and \(D_j=\prod_{i\le j}p_i^{a_i}\). Use all nonrational Frobenius cycles of \(\mathbb P^1(\mathbb F_{q^D})\) as bounded coins. Their subset sums start at zero and end at \(q^D-q\). **The exact largest gap between consecutive attainable sizes is**
\[
 \boxed{ g=\max_{1\le j\le r}\{p_j-(q^{D_{j-1}}-q)\}.}
\]
Thus, if rational singleton sites may be left free, the exact number required to eliminate every gap is \(g-1\). If the allowed count of free rational sites is smaller, saturation is impossible. For example \(q=2,D=22\) needs eight singleton sites, not one (and cannot pay that budget); the gap from 2 to 11 is the obstruction. The displayed maximum is always at least the first prime \(p_1\).

## Why only a new prime creates a gap

Before admitting a new prime \(p_j\), include every cycle of a length dividing \(D_{j-1}\). Their total mass apart from rational points is \(M_{j-1}=q^{D_{j-1}}-q\), by the fixed-point count in that intermediate field. Every not-yet-included coin is at least \(p_j\). Thus if \(M_{j-1}<p_j\), the gap from \(M_{j-1}\) to \(p_j\) survives in the full support.

For the converse use the elementary translation bound: if an attainable set contains 0 and \(M\) and its largest gap is \(\le g\), adjoining a coin \(w\le M+g\) makes the union of the original set and its translate by \(w\), with no larger gap. Admit the primes in order, and within a prime's stage admit new divisors in increasing order. The first coin of length \(p_j\) is allowed by the displayed maximum. For a composite length \(d\) use its largest proper divisor \(e=d/p_{\min}(d)\), already admitted. When \(e\ge6\), the stock \(A_e\) of length-\(e\) cycles satisfies
\[
 eA_e\ge q^e-2q^{\lfloor e/2\rfloor}\ge 3\cdot 2^{e-2}\ge e^2.
\]
Thus its mass already pays for \(d\le e^2\). For \(e=4,5\) the stock is enough already at \(q=2\) (respectively three and six cycles); for \(e=4\) the smallest prime dividing \(d\) is necessarily 2. At \(e=2,3\) it is enough except for \(q=2,d=4,9\). In the first case the previous mass is at least 2 and \(g\ge2\). In the second case it is at least 6 and either \(g\ge3\) or the degree is also even and supplies two more sites from its 2-cycles. This proves the precise maximum. Adding \(h\) singleton coins thickens every attained point to an interval of \(h+1\) consecutive integers, so exactly \(h\ge g-1\) closes all gaps.

## Every attainable residue when there are two primes

Let \(D=p^\alpha\ell^\beta\), with \(p<\ell\). Put
\[
 A=(q^{p^\alpha}-q)/p,\quad B=(q^{\ell^\beta}-q)/\ell,\quad
 C=(q^D-q^{p^\alpha}-q^{\ell^\beta}+q)/(p\ell).
\]
The pure \(p\)-lengths produce the interval \([0,A]\) in units of \(p\), and likewise for \(\ell\), by the prime-power interval lemma. Given size \(k\) and \(h\) free units, try each \(t=0,\ldots,h\). Set \(n=k-t\), and take the unique \(0\le i_0<\ell,\ 0\le j_0<p\) with \(p i_0+\ell j_0\equiv n\bmod p\ell\). Then **\(k\) occurs iff at least one try passes**:
\[
 i_0\le A,\quad j_0\le B,\quad
 0\le\frac{n-p i_0-\ell j_0}{p\ell}
 \le C+\left\lfloor\frac{A-i_0}{\ell}\right\rfloor+
          \left\lfloor\frac{B-j_0}{p}\right\rfloor .
\]
Indeed the two pure reservoirs supply the two quotient intervals in the right-hand side independently. All mixed coins are multiples of \(p\ell\). Dividing those lengths by \(p\ell\), their support is \([0,C]\): start with unit coins from length \(p\ell\), then any later mixed \(d\) can remove a prime factor while remaining mixed, leaving a previously admitted \(e\ge p\ell\ge6\). That stock pays for the larger step by the same \(eA_e\ge e^2\) estimate (the removed prime is at most \(e\)). This proves sufficiency, and the residue and stock bounds give necessity.

In particular with no free units, the reflected numerical-semigroup test is exact for these degrees **iff \(A\ge\ell-1\)**. The other cap \(B\ge p-1\) holds for every \(q\ge2\). If both caps hold, the lower inequality is ordinary \(p,\ell\) semigroup membership, and the upper inequality is semigroup membership of the complement: use residues \(A-i_0\bmod\ell,\ B-j_0\bmod p\) for the complement. If \(A<\ell-1\), at least one residue is entirely absent despite both semigroup tests holding in its middle. Indeed the semigroup has no gaps above \((p-1)(\ell-1)\), and this middle interval contains a full period of length \(p\ell\), since \(q^D-q\ge2^{p\ell}-2>3p\ell\). This separates the familiar *edge* gaps from the new bounded-stock *interior* gaps.

For example, with \(q=2,D=22\) and no free units there are two pure quadratic quotient choices \(i_0=0,1\); all other quadratic-index residues modulo 11 are missing everywhere. One must distinguish filling the two semigroup edges from supplying enough short cycles to see any point of a missing residue.

Archive transfers: [Ferrers and Vitali overlap bounds](https://github.com/eliottcassidy2000/math/blob/ade35272f569b6987522aef37194e32f8c8b6b08/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) suggest measuring the largest hole rather than asserting a central interval; [Pollock's four-cube local residue census](https://github.com/eliottcassidy2000/math/blob/ade35272f569b6987522aef37194e32f8c8b6b08/05-knowledge/results/pollock_four_cube_records_cube_divisibility_20261210.md) separates local coverage from the supplying family; [the 11-square octic packing](https://github.com/eliottcassidy2000/math/blob/ade35272f569b6987522aef37194e32f8c8b6b08/05-knowledge/results/square11_octic_langlands_collatz_20261006.md) motivates preserving exact bounded geometry rather than an unbounded generating pattern. Here the actual records are the prime arrival order, intermediate orbit stock, and the remaining residue caps.
