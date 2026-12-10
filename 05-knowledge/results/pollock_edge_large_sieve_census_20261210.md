# A large-sieve census of the next Pollock shell

**Unconditional.** Fix an offset-sum layer \(s\in\mathbf Z_{>0}\). Among \(X\le m\le2X\), let \(N_s(X,H)\) count the unordered nonrigid positive integer triples of product \(m^3\) in this layer whose norm excess over the sharp edge is in \([0,H]\). For \(1\le H\le X^{1/4}\), with \(s\) fixed and \(X\) sufficiently large,
\[
 N_s(X,H)\ll_s H^2X^{-1/4}\log(2H).
\]
For example the width \(H=X^{1/6+\varepsilon}\), \(0<\varepsilon<1/12\), contains at most \(O_s(X^{1/12+2\varepsilon}\log X)\) triples. This counts the triples jointly over the dyadic interval, rather than bounding the next gap for an individual \(m\). The [moving Pell construction](https://github.com/eliottcassidy2000/math/commit/9c6ca4f67f0550aab60e6757781edec799697f26) lies outside this small-width regime. No existence at the scale of the upper count is claimed.

## An injective cofactor reduction

Write the legs \(m-u,m+b,m+c\), \(b+c=u+s\), and let \(L=\sum (m+{\rm offset})^2-3m^2\). Let \(u_0\) be the positive root of \(m=u_0+3u_0^2/(4s)\). As in the [exact edge conversion](pollock_edge_square_and_bounded_slope_strata_20261210.md), the edge is \(E=4ms+s^2-2su_0/3\). Every triple in this window has one negative offset and
\[
 d=\frac{u^3}{m-u}\asymp_s\sqrt X,\quad h=4su-3d,\quad
 L-E=\frac23 h+\frac{2s}3(u_0-u).
\]
For nonrigid triples \(h>0\) for large \(X\), and \(u_0>u\), so \(h\le3H/2\). The quartic of the next-shell analysis is
\[
 F_k(h)=9h^4+8s^2 h^3+6kh^2+24s^2 kh+k^2+16s^4 k
       =16s^2 k z^2,\qquad z=|b-c|,
\]
where \(k=h^3/d\in\mathbf Z_{>0}\) since \(d\mid u^3\) and \(h\equiv 4su\bmod d\). In particular \(k\le C_s H^3X^{-1/2}=:K\). If \(K<1\) the window is empty. A pair \((h,k)\) determines \(d=h^3/k\), \(u=(h+3d)/(4s)\), \(m=u+u^3/d\), and \(z\ge0\) uniquely if it exists; it then determines the unordered legs. No integrality or positivity conditions have been discarded in this injectivity claim. In the upper bound we may discard conditions other than \(k\mid h^3\) and the quartic square test.

There is only one singular cofactor, since the discriminant of the displayed polynomial in \(h\) is \(2^{20}3^3s^4k^2(k-s^4)^3\), by the quartic resultant. The cofactor \(k=s^4\) is a fixed square. Its [elementary near-square exclusion](pollock_edge_square_and_bounded_slope_strata_20261210.md#square-stratum-an-elementary-near-square-obstruction) bounds \(h\) by a constant depending on \(s\), hence also \(d\) and \(m\). We may therefore omit it for sufficiently large \(X\).

## Sieve in the primitive clock, then sum cofactors

Define \(\ell(k)=\prod_{p^a\parallel k}p^{\lceil a/3\rceil}\). The divisibility \(k\mid h^3\) is exactly \(h=\ell(k)t\). For fixed \(k\) put \(T=\lfloor 3H/(2\ell(k))\rfloor\) and skip \(T=0\). At every sufficiently large prime \(p\) not dividing \(2sk\ell(k)\operatorname{disc}(F_k)\), the polynomial \((16s^2k)^{-1}F_k(\ell(k)t)\) is a squarefree quartic in \(\mathbf F_p[t]\). Its values that are squares, including zero, occur on at most \((p+3\sqrt p+4)/2\) residues by the [Weil character-sum bound](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/5604-11511_2006_Article_BF02547751.pdf#page=1). Thus for \(p\ge101\) at most \(3p/4\) residues are occupied by actual solutions.

Let \(A\subset[1,T]\) denote any set of surviving \(t\)'s, and use \(S(\alpha)=\sum_{t\in A}e^{2\pi i t\alpha}\). For each such prime,
\[
 \sum_{a=1}^{p-1}|S(a/p)|^2
 =p\sum_{r\bmod p}|A_r|^2-|A|^2\ \ge\ |A|^2/3 .
\]
Apply the [Montgomery–Vaughan large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=1) to primes \(Q/2<p\le Q\), \(Q=\lfloor\sqrt{T}\rfloor\), with the stated exceptions. The rational frequencies are \(Q^{-2}\)-spaced; the sum is \(O((T+Q^2)|A|)\). The product of the excluded primes divides an integer of size \(O_s((2H)^{C})\) for an absolute \(C\), since \(k\le C_s H^3X^{-1/2}\ll_s H\) in this range. At most \(O_s(\log(2H)/\log Q)\) primes in the block are excluded. When \(Q\ge C_s'\log(2H)\) and \(C_s'\) is sufficiently large, the prime number theorem supplies \(\gg Q/\log Q\) good primes. This yields \(|A|\ll \sqrt{T}\log(2T)\). For smaller \(Q\), the trivial bound \(T\ll_s\sqrt{T}\log(2H)\) gives the same needed estimate. In all cases the fixed-cofactor contribution is
\[
 \ll_s \sqrt{H/\ell(k)}\log(2H).
\]

Write uniquely \(k=a b^2 c^3\), with \(a,b\) squarefree and coprime, and \(c\) arbitrary. Then \(\ell(k)=abc\), including when \(c\) shares primes with \(a,b\). Dropping the restrictions on \(a,b\) after the factorization and summing first over \(a\) gives
\[
 \sum_{k\le K}\ell(k)^{-1/2}
 \ \le\ \sum_{b,c}\frac1{\sqrt{bc}}\sum_{a\le K/(b^2c^3)}a^{-1/2}
 \ \ll\ \sqrt K\sum_{b,c}b^{-3/2}c^{-2}
 \ \ll\ \sqrt K.
\]
Hence \(N_s(X,H)\ll_s \sqrt{HK}\log(2H)\), as asserted. It is the cube-divisor clock \(\ell(k)\), not the unweighted number of cofactors, that controls the summation. The bound is also valid for the number of distinct \((m,L)\) pairs, which is at most the number of triples.

[Exact replay](../../04-computation/verify_pollock_edge_large_sieve_census_20261210.js) compares two integer decoders in the box $1\le h\le112$, $1\le d\le4000$ and checks forty quartic resultants. The decoders agree on 4, 4, and 1 triples in layers 1, 2, and 3; the finite check is not evidence for the asymptotic bound.

Archive links: the [degree-resolved Hall cut](https://github.com/eliottcassidy2000/math/commit/534e6960ff7698217fe0b14fd8523c7d5a418d49) suggested restricting the available prime block before counting; the [Sylow-profile comparison](https://github.com/eliottcassidy2000/math/commit/3a6d7f5702feffdfcf979f6425f221f9a3746e0d) suggested splitting the exceptional discriminant stratum; the [body-weighted Ramanujan expansion](https://github.com/eliottcassidy2000/math/commit/3b089550826c8d2045fdebccc593c6b3767d71fe) suggested summing the primitive-clock cost instead of counting all cofactors equally.
