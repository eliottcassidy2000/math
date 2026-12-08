# Klein order-seven orientation: local Artin pole bounds and the first-prime target

**Scope.** PROVED: restriction identities and multiplicity thresholds for a Galois extension \(L/K\) with group \(G=\mathrm{PSL}_2(\mathbf F_7)\). CONDITIONAL on RH for \(\zeta_L\): the first-prime realization on \(\Re(s)>1/2\). OPEN: the arithmetic estimate on the line, and Artin holomorphy in this sector. This uses neither an unproved automorphic lift nor Dirichlet GRH to infer it.

## Inheritance and distinction

The [fixed-height automorphic stream](https://github.com/eliottcassidy2000/math/commit/3ed97e30423157b541b4715eeac21924abb01c11) detects off-line singularities without relying on absolute phase. The [overlapping Haar windows](https://github.com/eliottcassidy2000/math/commit/2949a1cb25d0178f91273c0b9430ff9ffee7ed32) average before taking squared lengths, and the [prime-pair model](https://github.com/eliottcassidy2000/math/commit/25fc45c37941820e76078a3f8c9058f14e791a96) shows that canceling a leading diagonal does not control the actual residual. Here the sides are the **same** prime ideals seen through the two conjugate three-dimensional characters. The orientation is the distinction between inverse Frobenius classes of order seven; it is not an unweighted tournament arrow. The even readout loses the signed seven-class contrast; the odd readout restores it. See [Heilbronn character background](https://doi.org/10.1090/BULL/1492) and the [group character data](https://groups.qft.org/atlas/groups/psl-2-7/).

## Local orders

Let \((a,b,c,d,e,f)\) be signed Artin orders at \(s_0\) in the open critical strip, in dimensions \(1,3,\bar3,6,7,8\). Restriction to \(S_4\) and \(C_7\rtimes C_3\) gives honest characters: all irreducibles there are monomial, so these restrictions count orders of Hecke factors holomorphic at \(s_0\). For \(S_4\) the multiplicities in the order \(1,1',2,3,3'\) are
\[
 A=a+d,\quad E=e,\quad P=d+f,\quad P+E,\quad Q=b+c+e+f.
\]
For the order-21 subgroup the three linear multiplicities are \(a+e,f,f\); the two degree-three multiplicities are \(U=b+P+E,\ V=c+P+E\). One obtains these rows by taking weighted inner products on the respective subgroup classes. In \(S_4\) the size-six transposition and size-three double-transposition classes both land in the Klein order-two class; in the order-21 subgroup the two classes of elements of order seven are inverse to each other. In particular \(a,e,f\ge0\). The degree of the Heilbronn character is
\[
 m=\operatorname{ord}_{s_0}\zeta_L=A+4E+5P+3Q.
\]
No pole is possible when \(m\le2\): then \(P=E=Q=0,\ d=-f,\ b,c\ge0\), hence \(b=c=f=0\) and \(d=0\). When \(m=3\) the only pole vector allowed by these constraints is \((1,0,0,-1,0,1)\), since \(P=E=0\) and \(Q=b+c+f\ge1\) when \(f>0\). If \(a=0\) then \(d=A\ge0\) and a three-dimensional pole of order \(r\) requires \(P+E\ge r\), hence \(m\ge4r\). Equality with \(r=1\) allows exactly \(\chi_7-\chi_3\) or \(\chi_7-\bar\chi_3\). For \(K=\mathbf Q,\ s_0=1/2\) we have \(a=0\) and \(b=c\); a three-dimensional pole of order \(r\) then requires \(E+f\ge2r\) by \(Q\ge0\), hence \(m\ge8r\). Equality allows \(2r\chi_7-r\chi_3-r\bar\chi_3\); these are admissible local patterns, not reported poles.

At each point holomorphy of the six factors is equivalent to \(A\ge a\) and \(U+V-2(P+E)\ge |U-V|\). At an off-line point where \(\zeta_L\) has no zero, the degree is zero. The restrictions to all cyclic groups are honest characters of degree zero, so the Heilbronn character vanishes on every element. Thus RH for \(\zeta_L\) rules out off-line zeros **and poles** of every factor, without assuming holomorphy.

## Exact arithmetic alignment

On classes \(1,2,3,4,7_+,7_-\), the sum of the degree-three characters is \((6,-2,0,2,-1,-1)\); their difference is zero except for \(\pm i\sqrt7\) on \(7_\pm\). Write \(S_\epsilon\) for the first-prime sum weighted with the former vector times \(\cos(t\log N\mathfrak p)\) and \(I_\epsilon\) for the oriented \(7_\pm\) sum weighted with \(\pm\sqrt7\sin(t\log N\mathfrak p)\); both use \((N\mathfrak p)^{-1/2-\epsilon}\), and omit ramified primes. Under RH for \(\zeta_L\), [effective Chebotarev](https://websites.umich.edu/lagarias/PUBLICATIONS/papers.html) gives convergence for \(\epsilon>0\). For the prime-square terms the averages are zero for both character combinations: the class sizes are \(1,21,56,42,24,24\), and the symmetric square-class total is \(6(1+21)-2\cdot42-48=0\). The antisymmetric total cancels by inversion. The fixed-field Chebotarev error gives boundedness of the square terms as \(\epsilon\downarrow0\); higher powers are absolutely summable. Local ramified factors have no singularity at this real part. Euler expansion and the local orders then give, at each fixed \(t\),
\[
 S_\epsilon(t)+|I_\epsilon(t)|
 = -2\min(b,c)\log(1/\epsilon)+O_t(1).
\]
A sublogarithmic upper bound is enough; small absolute imbalance is not necessary. A single Euler factor cannot provide the needed dominance, since on a \(7\)-edge at phase \(\pi/2\) the even term is zero and the oriented term has full size.

**Power-sidecar extension.** Write \(D(g)=0,\pm1\) for the normalized oriented class function and \(Z(s)=\sum_{\mathfrak p\ {\rm unram}}D(\mathrm{Frob}_{\mathfrak p})(N\mathfrak p)^{-s}\). Exactly \(D(g^j)=(j/7)D(g)\), where \((j/7)\) is the Legendre symbol, also zero for multiples of seven. In the absolutely convergent range the oriented Euler log, divided by \(i\sqrt7\), is \(\sum_{j\ge1}(j/7)Z(js)/j\), omitting ramified factors. The inverse coefficients are \(\mu(j)(j/7)/j\), by complete multiplicativity. Under RH for \(\zeta_L\) the correction made of all \(j\ge2\) is holomorphic on \(\Re s>1/4\): the finitely many small \(j\) use Chebotarev convergence and the tails converge normally. This locates the pole obstruction in the first-prime comparison, not in its power completion.
