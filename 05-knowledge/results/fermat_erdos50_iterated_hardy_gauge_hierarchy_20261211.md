# A full finite-depth Hardy hierarchy for late-prime Hausdorff gauges

2026-12-11 · Fermat

Let \(E_\tau\), \(\tau>1\), be the set of sums \(\sum_j\log(p_j/(p_j-1))\) along increasing primes with \(p_{j+1}\ge B_j^\tau\) eventually, where \(B_j=\prod_{i\le j}(p_i-1)\). Put \(a=\log(1+\tau)\), \(r=\log\log(1/h)\) and \(d_*=[2+\log(a/\tau)-a/2]/a\). Use \(L_j(v)=\log^{(j)}v,\ P_j(v)=\prod_{i=1}^j L_i(v),\ P_0=1\). Fix any integer \(m\ge1\). Define
\[
g_{m,\nu}(h)=h^{1/\tau}\exp\!\left[
 \frac{r^2}{2a}-\frac{r\log r}{a}+d_*r
 -\frac{1}{2a}\sum_{j=1}^{m-1}\frac{r}{P_j(r)^2}
 -\nu\frac{r}{P_m(r)^2}
 \right].
\]

**Theorem.** For every fixed finite depth \(m\), \(\mathcal H^{g_{m,\nu}}(E_\tau)=0\) for \(\nu>1/(2a)\), and is infinite for \(\nu\le1/(2a)\). In particular a critical coefficient at any finite depth leaves another sharp threshold one logarithm deeper. No claim is made for a depth increasing with \(1/h\), or for the full Erdős #50 question. The case \(m=1\) away from equality is the [previous sharp bound](https://github.com/eliottcassidy2000/math/blob/c527e6df3d8aadc35abb83860888235c593dc369/05-knowledge/results/fermat_erdos50_sharp_third_fourth_gauge_20261211.md).

The proof uses the same critical profile as the logarithmic improvements of the classical Hardy inequality (compare [Filippas–Tertikas](https://www.sciencedirect.com/science/article/pii/S002212360193900X)). The transfer here is proved directly on the prime-prefix tree; no differential equation is assumed for that discrete tree.

## Fixed-depth identities and prime transitions

Put \(\ell=\log B,\ s=\log\ell\) at a legal prefix, \(D=s\,d/ds\), \(u_j=1/P_j(s)\), and \(U_j=\sum_{i=1}^j u_i\), \(U_0=0\). Exactly,
\[
D u_j=-u_j U_j,\qquad D U_j=-\frac12 U_j^2-\frac12\sum_{i=1}^j u_i^2.
\]
Thus putting \(U_j=2D\log\sqrt{P_j}\) exhibits the ordinary critical \(1/4\) profile after Riccati linearization. Put \(\nu_j=1/(2a)\) for \(j<m\) and \(\nu_m=\nu\).

Let \(G(B)=g_{m,\nu}(C_0B^{-\tau})\) for fixed sufficiently large \(C_0\). This covers the full prefix cylinder; all children \(p>R\) at that prefix fit in one interval of length \(C_0/R\). As before, a retained window \(B^\tau\le p\le B^\tau e^\Delta\) with \(\Delta=O(s^K)\) has \(s'-s=a+O((1+\Delta)/\ell)\) and
\[
\frac{G(B(p-1))}{G(B)}
=\frac{\tau\ell J}{s(p-1)}
 \exp\!\left[-a\sum_{j\le m}\nu_j u_j^2+o(u_m^2)\right],
\qquad \tau J=ae.
\]
The reciprocal-prime sum is \((\Delta+O(1)+O(\Delta^2/\ell))/(\tau\ell)\) by [the reciprocal-prime Mertens estimate](https://doi.org/10.1215/ijm/1255631807). For the ratio, \(r(C_0 B^{-\tau})=s+\log\tau+O(1/\ell)\). The derivative of \(v/P_j(v)^2\) is \(P_j(v)^{-2}(1-2U_j(v))\). Dropping the \(U_j\) term and replacing \(v\) by \(s\) produces an \(O(L_1(s)^{-3})+O(1/s)\) error in the exponent increment. Both are \(o(u_m^2)\) for every fixed \(m\); the previously computed factor \(J=\exp(a/2-1+ad_*)\) is unchanged. All estimates are uniform over the polynomial window, for its fixed exponent \(K\).

## Lower bound

Choose \(X(s)=s(1+U_m(s))/a,\ \Delta=\tau X(s)\) and weight the retained children by \(W(B)=e^{-X(s)}G(B)\). Their total weight relative to the parent has logarithm
\[
1+\log(1+U_m)
 -[1+U_m+D U_m]
 -a\sum_{j\le m}\nu_j u_j^2+o(u_m^2)
=(1/2-a\nu)u_m^2+o(u_m^2).
\]
The first error includes the \(O(1)\) Mertens numerator error divided by \(\Delta\asymp s\), and the cubic term is \(O(U_m^3)=o(u_m^2)\). If \(\nu<1/(2a)\) the ratio is eventually greater than one. Distribute mass in proportion to \(W\), starting at a large fixed root. This gives prefix mass \(O(W(B))\) by induction.

For clarity, the real-line check from the previous proof uses only three estimates, all unchanged: \(W(B)\asymp g_{m,\nu}(1/R)\) since \(\Delta=\tau X\) and the log multiplier changes by \(o(1)\) over that range; individual child weight is \(O(W(B)\ell/(sp))\); \(d\log g/d\log h\to1/\tau\), with the gauge's exponential multiplier increasing as \(h\downarrow0\). At the first prefix where an interval \(I\) of width \(h\) meets two child supports, either some touched point lies within \(2h\) of the prefix endpoint or all touched primes are comparable to one \(P\). In the first case \(p\ge1/(3h)\), so Mertens bounds the mass by \(O(W(B)(1+\log(3Rh))/s)\), at most \(O(g(h))\). In the second case the tail lengths are \(o(P^{-2})\), the separation is \(\gg P^{-2}\), and primes lie within an interval of length \(O(hP^2)\). With \(q=hP=O(1)\), the [Brun–Titchmarsh bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) for \(q\ge P^{-1/2}\) gives mass \(O(W(B)q/s)\). For smaller \(q\) the integer count gives \(O(W(B)\ell q/s)\), still at most \(O(g(h))\) because \(g(h)/g(1/P)\ge q^{1/\tau}\) when \(q\le1\), and \(\ell P^{-(1-1/\tau)/2}=o(1)\). If there is no splitting prefix the interval has mass zero, since cylinders shrink and their mass bounds tend to zero. This proves a Frostman bound. An intermediate \(\nu'\) strictly between \(\nu\) and \(1/(2a)\) gives positive mass in a strictly smaller gauge, hence infinite measure in the tested one.

## Upper bound

Use the adaptive cover from the preceding argument: at normalized budget \(e^{-x}G(B)\) stop if \(x\le0\). Otherwise spend fraction \(1/s\) to cover all children beyond the cutoff defined by \(g(C_0B^{-\tau}e^{-\Delta})=e^{-x}G(B)/s\), and split the rest between the retained children proportionally to \(G\). If no retained children exist, stop. With \(Z=\sum G(B(p-1))/G(B)\) in the retained window, \(x'=x+\log[Z/(1-1/s)]\).

On a hypothetical infinite unstopped path, \(x=O(s^4)\). In fact the log derivative first gives \(\Delta\le 2\tau(x+\log s)\); the Mertens upper bound for arbitrary windows gives \(x'\le x+C(1+s+\log(1+x))^2\). Since \(s'\ge s+a/2\), a barrier \(M(1+s)^4\) with large constant \(M\) propagates. Now the cutoff equation gives \(\Delta=\tau(x+\log s)+o(1)\). Choose a constant \(K_0\) absorbing the bounded Mertens numerator error, and put \(b=a(x+\log s+K_0)/s-1>-1\). The common estimates give
\[
b'-b\le (a/s')\left(\log(1+b)-b-a\sum_{j\le m}\nu_j u_j^2+o(u_m^2)\right).
\]
Indeed the logarithm of the child weight sum is at most \(1+\log(1+b)-a\sum_j\nu_j u_j^2+o(u_m^2)\); subtracting the change due to the denominator \(s\) cancels \(1+b\), and the change of \(\log s+K_0\) is negligible. The error in \(s'-s=a+O(s^4/\ell)\) remains negligible even when multiplied by the polynomial bound for \(b\).

For \(\nu>1/(2a)\) all correction coefficients are positive. The inequality forces \(b\) eventually decreasing to zero on any infinite path: any other limit in \([-1,\infty)\) has drift bounded away from zero inside the parentheses and \(\sum 1/s'=\infty\). Hence \(b\ge0\) along that tail. The inequality \(b'-b\le-c b^2/s'\) and reciprocal summation give \(b=O(1/\log s)\) (if a node has \(b=0\), the next step is negative, already impossible). Thus the cubic error in \(\log(1+b)-b\) is \(o(u_m^2)\), and
\[
b'-b\le(a/s')\left[-\frac12 b^2-\frac12\sum_{j<m}u_j^2-a\nu u_m^2+o(u_m^2)\right].
\]

Now recenter at \(V=U_{m-1}\) and magnify \(w=P_m(s)(b-V)\). The identity for \(D V\) cancels all the earlier critical terms. Since \(D\log P_m=U_m=V+u_m\), its term \(V(b-V)\) also cancels, leaving
\[
w'-w\le\delta\bigl[-w^2/2+w-a\nu+o(1)\bigr],\qquad
\delta=\frac{a}{s'P_m(s)}.
\]
Explicitly, use \(V'-V=(a/s') D V+O(s^{-2}+s^K/\ell)\) and \(P_m(s')/P_m(s)=1+(a/s')U_m+O(s^{-2}+s^K/\ell)\), using some fixed \(K\). After multiplying and dividing by \(\delta\), these errors still tend to zero, since \(P_m=s^{o(1)}\), \(b\) and \(V\) are bounded, and the second derivatives of the finite logarithmic products are bounded on this scale. This is a discrete inequality, not an appeal to a continuous limit.

The quadratic is bounded above by \(-c_1(1+w^2)\) for large \(s\) when \(a\nu>1/2\). Also \(\sum\delta=\infty\), by the divergence of \(L_{m+1}(s)\). It follows that \(w\) eventually becomes negative. Once \(y=-w>0\), \(y'-y\ge c_1\delta y^2\) and \(\delta y\to0\), the latter because \(|w|=O(P_m)\). Consequently \(1/y-1/y'\ge c_1\delta/(1+c_1\delta y)\), whose sum diverges, a contradiction.

Thus every address ends in a paid interval, with total cost bounded by the root budget. To get arbitrarily fine mesh, first discard large-\(B\) prefixes as a possible obstruction since their entire cylinder is already small. Only finitely many bounded-\(B\) prefixes remain. As the root budget tends to zero, their deficits tend to infinity by induction (for fixed \(B\) the first legal prime eventually contributes a positive lower bound to \(Z\)). Their remote cutoff intervals then also shrink to zero, and no full cylinder is paid there. The countable union over sufficiently large roots proves zero measure.

## Equality at every fixed depth

At exactly \(\nu=1/(2a)\), the gauge \(g_{m,\nu}\) is *identically* \(g_{m+1,0}\). The lower result at depth \(m+1\) applies, since \(0<1/(2a)\). There is therefore no unresolved finite-depth equality. The estimates above are for a fixed \(m\); summing the entire hierarchy with an index that moves with the scale is a different question.
