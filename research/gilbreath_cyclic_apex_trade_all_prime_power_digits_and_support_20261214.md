# Exact prime-power visibility and support of cyclic finite-difference trades

The [apex parity-trade polynomial](https://github.com/eliottcassidy2000/math/blob/6110e7c7a4ebf18ca274ac43635e21a29e43f7a6/research/ramanujan_gilbreath_apex_parity_trade_exact_cyclic_digits.md) factors as \(\prod_i(1-X^{h_i})\). Its first visible digit can be computed at **every** prime power, with heterogeneous step valuations and a prime-to-\(p\) clock. This extends the prime-size calculation. When all steps are one, the underlying lower congruence lies in the classical [Fleck–Weisman prime-power binomial setting](https://arxiv.org/abs/math/0508087); the argument below determines the minimum valuation over the entire signed histogram and the first visible order.

Let \(N=p^am\), \(a\ge1,\ p\nmid m\), and write \(q=p^a,\ b=q/p,\ \phi=q-b\). Work in \(\mathbb Z[X]/(X^N-1)\). If any \(h_i\equiv0\bmod N\) the whole histogram is zero. Otherwise put
\[
 D=\sum_{i:\,m\mid h_i} p^{v_p(h_i)}.
\]
The exact valuation common to all histogram coefficients is
\[
 \boxed{\ \max\{0,\ \lfloor(D-b)/\phi\rfloor\}\ }.
\]
On a **pure** \(p^a\) clock, if this exponent is \(s\), the first nonzero digit has exact \((1-X)\)-order \(r=D-s\phi\) in \(\mathbb F_p[X]/((1-X)^q)\). It occupies at least \(\prod_j(r_j+1)\) residue bins, where \(r_j\) are the base-\(p\) digits of \(r\). This last support bound is sharp for an abstract polynomial of that order (use \((1-X)^r\)); no claim is made that every leading histogram has minimum support.

## Integral weighted reduction on the clock

Put \(Y=1-X\) in the pure \(q\)-clock. In the unique representative of \(Y\)-degree \(<q\), weight a term \(p^kY^j\) by \(k\phi+j\). The relation from \((1-Y)^q-1\) replaces \(Y^q\) by a unit times \(pY^b\) plus terms of strictly higher weight. Indeed \(v_p(\binom qj)=a-v_p(j)\) for \(0<j<q\), by writing \(\binom qj=(q/j)\binom{q-1}{j-1}\), whose second factor is a unit mod \(p\). The unique smallest weighted term on the right is \(j=b\): if \(v_p(j)=a-1\) the next choices are larger multiples of \(b\), and all others have weight at least \(2\phi+j>q\). Repeated reduction never lowers weight, and the leading monomial reduces without cancellation.

If \(v_p(h)=c<a\), the factor \(1-(1-Y)^h\) has unique least-weight term a unit times \(Y^{p^c}\). One may reduce \(h\) modulo \(q\) first. In characteristic \(p\) the first nonzero term is in degree \(p^c\), and the lower-degree terms divisible by \(p\) have weight at least \(\phi+1>p^c\). Thus the product starts at weight \(D\). Its unique leading monomial becomes a unit times \(p^sY^r\), where \(s=0,r=D\) if \(D<q\), and otherwise \(b\le r<q\) with \(D=s\phi+r\). No other coefficient can have smaller \(p\)-valuation: if \(s>0\), every representative term with valuation at most \(s-1\) has weight at most \(s\phi+b-1<D\). Nor can any higher-weight term of valuation \(s\) have \(Y\)-degree below \(r\). The change between the \(X\) and \(Y\) bases is integral unit triangular, so this is exactly the common coefficient valuation, not merely an estimate after evaluation at a root.

For mixed \(N\), extend scalars to an unramified \(p\)-adic ring containing the \(m\)-th roots of unity. Decompose into pure \(q\)-clocks by \(X=\zeta Z,\ Z^q=1,\ \zeta^m=1\). Distinct components are comaximal already mod \(p\), and this extension and decomposition preserve common divisibility. On the component of order \(f=\operatorname{ord}(\zeta)\), factors with \(f\nmid h_i\) have nonzero constant at \(Z=1\) modulo \(p\): they have unique leading weight zero. The others contribute \(p^{v_p(h_i)}\) as above, or make the entire component zero if \(q\mid h_i\). The smallest valuation therefore occurs at a primitive \(m\)-th root, since every other divisor \(f\mid m\) can only add contributions. This proves the global formula.

## Number of visible bins on a pure clock

For a nonzero polynomial \(G\) of degree \(<p^a\) with exact root multiplicity \(r\) at \(X=1\) in characteristic \(p\), write \(G(X)=\sum_{j<p} X^j G_j(X^p)\). Let \(n\) be the smallest multiplicity among nonzero \(G_j\), and let \(c_j\) be the coefficient of \((X-1)^n\) in \(G_j\). After extracting \((X-1)^{pn}\), the next \(p\) low orders are governed by \(\sum_j c_jX^j\); all other terms have an extra factor \((X-1)^p\). Its exact order \(e\) is \(<p\), and \(r=pn+e\). The prime-size Vandermonde test gives at least \(e+1\) nonzero \(c_j\). Each corresponding \(G_j\) has exact order \(n\), and their coefficient positions in \(G\) are disjoint. Induction gives the digit product claim, starting from constant polynomials. At \(r=q-1\) the normalized digit is a nonzero uniform column.

## Exact finite check and boundary of transfer

Direct BigInt convolution checked 6,000 cases over primes 2,3,5,7, exponents 1–3, and mixed factors up to 10, with up to 38 steps. The modulus-3 actual-prime histogram \((0,-3,3)\) from the source theorem is the \(a=m=1,D=3\) instance.

For a marked Chan–Pak clock of size \(7p^a\), if an independent path-count derivation really produces this product of finite differences, the primitive-seven component charges only steps that preserve the seven-phase (\(7\mid h_i\)). A step rotating that phase contributes valuation zero there. This is an exact criterion to test an asserted finite factorization, in the spirit of the [seven-seam phase carrier](https://github.com/eliottcassidy2000/math/blob/f7f5dc38b2ffc877a0e811d5d5c312b9623311c8/research/rule90_chanpak_seven_seam_frobenius_phase_20261214.md). It does not assert that Hamiltonian path counts have that factorization, construct an absolute shtuka, or constrain the actual odd heights at the Gilbreath wall.
