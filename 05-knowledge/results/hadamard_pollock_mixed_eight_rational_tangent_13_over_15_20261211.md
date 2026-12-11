# A lattice line improves mixed Platonic eights to 13/15 for density one

December 11, 2026. Combine [Riemann's exact mixed-eight theorem](riemann_pollock_mixed_eight_tilted_lattice_windows_20261211.md) and [Cauchy's moving-prime-centre sieve](cauchy_pollock_tilted_prime_centre_exact_seven_20261211.md). We keep the same five cubics, the same index subfamilies, any three prescribed families \(F,G,H\), and fixed shares \(6\alpha+\beta+\gamma=1\) with all shares positive. For any fixed \(\eta>0\), a density-one set of targets \(N\) has exact representations by six distinct \(F\)-values and singletons from \(G,H\), all eight positive and pairwise distinct, with deviations from the prescribed shares
\[
             O\big(N^{13/15}(\log N)^{2/5+\eta}\big).
\]
This is more tightly balanced but not pointwise; the prior mixed theorem remains pointwise at exponent \(17/18\). The seven-term result has fewer summands and is not superseded.

## 1. Move the real tangent with the prime

Work in a target block \([N_0,N_0+L]\), \(X=N_0^{1/3}\), \(h=X^{3/5}(\log X)^{2/5+\eta}\), \(j=h^2/X\), \(L\asymp Xh^2\). As in the mixed theorem let \(F(U)=\alpha N_0,\ G(V)=\beta N_0,\ H(W)=\gamma N_0\), using the large positive roots. Search \(m\in[U-2h,U-h]\), with associated prime \(p=m,\,3m+1,\) or \(m/3\) according to the same row and the small congruence cases. On a fixed target residue class modulo the mixed theorem's fixed \(D\), restrict to one admissible reduced class of \(p\) giving fixed singleton classes modulo \(D\). Those choices follow directly from its local CRT construction: \(m\) and \(p\) modulo \(D\) fix the target for the local singleton congruence. The short interval PNT in fixed progressions applies since \(3/5>7/12\), giving \(\asymp h/\log X\) primes.

For each \(m\), instead of leaving the singleton centre fixed, choose \(V_m\) by
\[
 G(V_m)=\beta N_0+6(\alpha N_0-F(m)).
\]
The identity \(6F(m)+G(V_m)+H(W)=N_0\) is exact, and \(V_m-V=O(h)\) by the mean value theorem near \(X\). Form the tilted window of length comparable to \(h\) and width comparable to \(j\), centred near \((V_m-Kj,W-Kj)\), tangent to the level set of \(G+H\) at that centre. Any point of this window changes the singleton sum by \(O(X^2j+Xh^2)=O(X^2j)\) relative to its biased centre, by the same Taylor estimate as before. A sufficiently large fixed \(K\) ensures
\[
 N-6F(m)-G(w_1)-H(w_2) \asymp X^2j>0
\]
throughout the permitted block and window. Thus whenever this difference takes the right congruences, its quotient by \(Cp\) is \(O(h^2)\), is 1 mod 8 and has exact 23-adic valuation one. This gives the same three disjoint reflected pairs \(m\pm16v_i\) by three squares; the original mod-16 value labels keep all terms distinct. The indices and all shifts are within \(O(h)\) of their prescribed centres, so value deviations are \(O(X^2h)\).

## 2. A short lattice vector produces \(\gg\sqrt{hj}\) distinct residues

The tangent has equation of direction \((1,\theta)\) with \(\theta=-G'/H'\) at the biased centre, bounded, negative and bounded away from zero for the fixed shares. In the singleton residue grid of step \(D\), take \(Q=\lceil\sqrt{h/j}\rceil\). Dirichlet approximation gives \(1\le q\le Q\) and \(a\in\mathbb Z\) with \(|a-\theta q|\le1/Q\). For all large \(X\), \(a\ne0\) and \(|a|=O(Q)\). Round the biased centre to its residue grid, and take the integer line of step \(D(q,a)\) there. Its tangential step is \(O(Q)\) and its normal step \(O(1/Q)\). Thus an interval of consecutive steps of size
\[
                       \gg\min(h/Q,jQ)\asymp\sqrt{hj}
\]
stays in the window. The same remains true if the initial grid point is translated by \(D\) in the second coordinate, using a reduced fixed segment length. The step interval has length less than \(p\).

On either such parallel line the sum \(G(w_1)+H(w_2)\) is a polynomial of degree at most three in the integer step. If its leading cubic coefficient is nonzero modulo \(p\), use it. Otherwise translating the base by \(D\) in the second coordinate changes the quadratic coefficient by \(3H_3 D^3 a^2\), where \(H_3\) is the nonzero cubic coefficient of \(H\). This is nonzero modulo \(p\) for large \(X\), since \(0<|a|\ll Q=o(p)\) and \(D,H_3\) are fixed. Hence at least one of the two lines is nonconstant modulo \(p\), even when an exact reflected cancellation makes the other line constant. Any residue has at most three preimages on that line. This proves the lower bound for the residue image, without a two-dimensional incomplete character-sum bound or any assumption on the irrationality of the tangent. The use of two parallel lines changes no local labels.

## 3. Large-sieve the actual residue image

On each fixed class write targets as \(N=r+Dz\). For each allowed prime take \(A_p\subset\mathbb F_p\) to be all \(z\)-residues for which the chosen line gives the required sum modulo \(p\). Since \(D\) is invertible modulo \(p\), from Section 2 its density is \(a_p=|A_p|/p\gg\sqrt{hj}/X\). Every hit is a genuine exact representation by Section 1 and the fixed congruences. Set \(\mu=\sum_p a_p\). Then
\[
          \mu\gg\frac{h\sqrt{hj}}{X\log X}
                 =\frac{h^{5/2}}{X^{3/2}\log X}.
\]
The normalized Fourier coefficients of each centered indicator have squared mass \(a_p(1-a_p)\le a_p\). Across different primes their nonzero frequencies \(b/p\) are separated modulo one by \(\gg X^{-2}\). The dual additive large sieve bounds the squared deviation of the hit count on the block by \(O((L+X^2)\mu)\). Hence at most \(O((L+X^2)/\mu)\) targets miss every line. This is \(o(L)\), because \(L\asymp Xh^2\gg X^2\) and \(\mu\gg(\log X)^{5\eta/2}\). Apply the argument separately on the fixed number of CRT classes and tile each dyadic range by such blocks, enlarging the last block if needed while retaining comparability. This yields density one and the claimed exponent after substituting \(X=N^{1/3}\).

One useful distinction: the guaranteed residue image here is the length of a *single rational lattice line* up to three-to-one folding, not the area of a tilted window. It is enough for the density-one sieve even where the pointwise Fourier test cannot use the full area. No statement of optimality is made for mixed eights or for multiple rational lines.
