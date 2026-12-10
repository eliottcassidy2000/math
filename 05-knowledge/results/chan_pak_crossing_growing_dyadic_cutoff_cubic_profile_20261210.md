# A growing dyadic cutoff for the full two-crossing gain spectrum

December 10, 2026 · Weil

For positive gaps \(n,m,\ell\), use the two-crossing gain
\[
G=2^{n+1}(2^m+2^\ell)+2^{m+\ell+1}3^n.
\]
The [fixed-dyadic ray census](https://github.com/eliottcassidy2000/math/tree/b540020db0a60e8ff8f96a972c743dd4c4771a5d/05-knowledge/results/chan_pak_crossing_dyadic_ray_census_20261210) and [full crossing-chain leading constant](https://github.com/eliottcassidy2000/math/commit/b08d7798c6cb3f4f48d9be3ea4ab819b15195d87) hold at fixed moduli. Here the **zero dyadic class can move with the gain cutoff**. Put \(T=\log_2 X,\ c=\log_2 3,\ A=2/(2+c)\). Uniformly for integers \(a\ge0\), an integer \(b\ge1\) held fixed, and all \(r\bmod3^b\),
\[
\#\{G\le X:\ 2^a\mid G,\ G\equiv r\bmod3^b\}
= \rho_b(r)V(a/T)T^3+O_b(T^2\log(2+T)),
\]
counting **distinct gains**. The cubic profile goes to zero at \(a/T=A\approx0.558\); even the maximum single valuation up to \(X\) is \(AT+O(\log(2+T))\). Here
\[
\rho_b(r)=
\begin{cases}
1/(2\cdot3^{b-1}),&3\mid r,\\
1/(4\cdot3^{b-1}),&3\nmid r,
\end{cases}
\]
and
\[
F_B(x)=\frac{A(1-x/A)_+^3-B(1-x/B)_+^3}{A-B},\qquad
V(x)=\frac{F_{1/2}(x)}{12(2+c)}
+\frac{F_{1/(1+c)}(x)}{6c(2+c)}.
\]
In particular \(V(0)=1/(12c)\), agreeing with the fixed-cutoff result after units are converted to base two. Exponents and residue laws concern the crossing family, not arbitrary Chan–Pak counts.

## 1. Remove collisions without restricting the chamber

Assume \(m\le\ell\) using reflection. The leading term \(L_0=2^{m+\ell+1}3^n\) shows \(m+\ell+cn\le T+O(1)\), and the ratio of the remaining terms to \(L_0\) is at most \(2^{1-m}(2/3)^n\). Discard \(m\le C\log(2+T)\), at a cost of \(O(T^2\log(2+T))\) parameter triples. For two retained triples with equal gain, the ratio of their leading terms is within \(O(T^{-C'})\) of one for arbitrarily large fixed \(C'\) by choosing \(C\) large. If the leading terms differ, [Matveev's logarithmic-form bound](https://www.mathnet.ru/eng/im314) on the two fixed logarithms \(\log 2,\log 3\) gives a lower bound \(T^{-C_0}\) for the nonzero log ratio. Thus the leading terms coincide exactly; unique factorization recovers \(m+\ell,n\). Equality of the residual terms then gives equality of \(2^m+2^\ell\), hence of the unordered pair, including the equal case. The lost triples can contribute at most their own count of additional gains. No new duplicates need be counted in the main term.

Outside the two tie planes \(m=\ell\) or \(n=\ell\) the valuation is exactly \(m+\min(n,\ell)+1\), since one of the three dyadic exponents is strictly least. The two tie planes cost \(O(T^2)\) triples. The true real cutoff and the valuation threshold can accordingly be replaced by
\[
m+\ell+cn\le T,\qquad m+\min(n,\ell)\ge a
\]
with a further \(O(T^2)\) boundary cost, uniform in \(a\). This follows from unit-thickness strips around a bounded list of planes in a box of side \(O(T)\).

## 2. Slice the three ordering chambers

In \(n\le m\le\ell\), let \((u,v,w)=(n,m-n,\ell-m)\). The cost is \((2+c)u+2v+w\), and the valuation expression is \(2u+v\). In \(m\le n\le\ell\), use \((m,n-m,\ell-n)\); the cost is \((2+c)u+(1+c)v+w\) and the valuation expression is again \(2u+v\). In \(m\le\ell\le n\) take \((m,\ell-m,n-\ell)\) with cost \((2+c)u+(1+c)v+cw\) and the same valuation expression. The changes of variables are unimodular.

Rescaling each chamber to the unit simplex leaves a tail constraint \(Az_1+Bz_2\ge x\). The tail fraction is exactly \(F_B(x)\): with \(s=z_1+z_2\), the simplex law has density \(6s(1-s)\) for \(s\), and the quotient \(z_1/s\) is uniform. Thus the tail integrates \(\bigl[(As-x)_+-(Bs-x)_+\bigr]/((A-B)s)\) against that density. Integration gives the stated cubic pieces. The chamber volumes before slicing are respectively \(1/[12(2+c)],\ 1/[6(2+c)(1+c)],\ 1/[6c(2+c)(1+c)]\). The last two use the same \(B=1/(1+c)\); adding gives \(V\).

For the ternary clock, discard \(n<b\), costing \(O_b(T^2)\); then
\[
G\equiv 2^{n+m+1}(1+2^{\ell-m})\pmod{3^b}.
\]
Across the fixed residue grid for \(n,m,\ell\) with period \(2\cdot3^{b-1}\), the two powers here are independent uniform units (the linear exponent map onto a pair of residues is surjective). If \(3\mid r\), fixing the first unit leaves exactly one allowed second unit. If \(3\nmid r\), only half the first units allow a unit second factor, and they each give one choice. This proves \(\rho_b\). Counting each residue-grid translate by the sliced volume has \(O_b(T^2)\) error uniformly in \(a\), again by lattice boxes meeting the finitely many moving planes. In particular every ternary class sees the same moving dyadic profile, but with a factor-two bias per class toward multiples of 3.

## 3. Maximal valuation, including the tie rays

In the three chambers the valuation expression is at most \(AT\), up to the bounded cutoff shifts, as the largest simplex coefficient is always \(A\). To retain a statement for every gain, inspect the tie planes. For \(m=\ell\), the first two terms combine; the only minimum tie is \(n=m-1\), and the extra factor \(1+3^n\) has valuation at most 2. For \(m<\ell=n\), factor \(2^{m+\ell+1}\) and examine \(1+3^\ell+2^{\ell-m}\). The valuation of \(1+3^\ell\) is 1 for even \(\ell\), 2 for odd \(\ell\), so ties require \(\ell-m=1\) or 2 respectively. In the first case \(3^\ell+3\) has valuation 2. In the second case use [Yu's fixed-base \(2\)-adic logarithmic-form bound](https://researchportal.hkust.edu.hk/en/publications/p-adic-logarithmic-forms-and-group-varieties-iii/) for \(3^\ell/(-5)-1\) to obtain \(v_2(3^\ell+5)=O(\log(2+\ell))\). This proves the global upper estimate. The diagonal \(m=n=\ell=t\) has valuation \(2t+1\) and \(\log_2G=(2+c)t+O(1)\), giving the lower estimate \(AT-O(1)\).

An exact BigInt replay at \(X=2^{150}\) found 169,397 distinct gains from 169,397 ordered-representative tuples. At cutoffs \(a=0,38,75,82,85\) the respective counts were \(169397,87390,1811,61,1\). The isolated value above the cubic endpoint illustrates why the tie analysis is separate from the volume formula.

### Archive draws

* [The piecewise-cubic switch wall](https://github.com/eliottcassidy2000/math/commit/7c1822d473805fce53ebd0643184571e7dddbaf3) suggested resolving the moving threshold on chambers rather than one asymptotic for all cutoffs.
* [The old/new tile decomposition](https://github.com/eliottcassidy2000/math/commit/3dd2b320063fd286d3d3b32524cb3f7649242653) suggested separating the lower-dimensional seam from the generic interior before counting.
* [The ten-reading Frobenius fiber product](https://github.com/eliottcassidy2000/math/commit/bc81ce3b4eaee26fcfc9022d1b3177576d1fa834) suggested computing the joint local clock before multiplying by a geometric count; positivity of the residue support does not make it uniform.
