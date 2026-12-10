# An integral slope obstruction in the remaining rank-two Hopf triangle

The [maximal-minor reduction](https://github.com/eliottcassidy2000/math/commit/8887132ca4a90bc6e06068edaa99332dc4991388) leaves a triangle of primitive weight lines in the rank-two Euler-sign problem. Here a single mixed characteristic class gives an exact test for whether those two normal weight lines propagate along a circle-fixed sheet. Under a low-degree vanishing or nilpotence condition it proves positivity when one line has multiplicity two.

## Statement

Let \(M\) be a closed oriented positively curved manifold with isometric \(T^2\)-action. Let \(F^f\) be a connected torus-fixed component with local weight lines \(\alpha,\beta,\alpha+\beta\), where \(\alpha,\beta\) are an integral basis, and the absolute weights are primitive with multiplicities \(a,b,c>0\). Let \(S_\alpha\) be the component of \(M^{\ker\alpha}\) through \(F\). Its normal bundle, regarded as complex using \(\ker\alpha\), splits along \(F\) as \(E_0\oplus E_1\) with weights \(\beta,\beta+\alpha\). Put
\[
 k=f-2a+2,\quad w=p_1(E_0\oplus E_1),\qquad u=c_1(E_1)-c_1(E_0),
\]
all classes over \(\mathbb Q\). Assume \(f>2\max(b,c)\), \(k\ge4\), and
\[
 w^j=0\text{ for some }4j\le k,\qquad
 u^\ell=0\text{ for some }2\ell\le k .
 \tag{1}
\]
In particular it suffices that the two classes themselves vanish.

Then every other \(T^2\)-fixed component of \(S_\alpha\) has dimension strictly below \(2a\). If \(a=2\), the odd rational cohomology of \(F\) vanishes, so \(\chi(F)>0\). If \(a=3\), odd rational cohomology can occur only in degrees \(3,f-3\). More generally, under (1) the orientation class of \(F\) cannot be written as a product of classes of degree below \(k\) having at least \(\lceil2a/3\rceil\) odd factors.

## 1. One characteristic class detects precisely the escaped slopes

Let \(K=\ker\alpha\), \(T'=\ker\beta\). They split \(T^2=K\times T'\) since the basis is integral. The normal bundle \(V=\nu(S_\alpha\subset M)\) has a complex structure from the oriented \(K\)-action. All complex \(K\)-weights are \(+1\) along \(F\), by the two primitive normal weights just specified. This remains so all along the connected \(S_\alpha\): \(K\) fixes the base pointwise and the fiber multiplicities of its characters are locally constant. Thus at any \(T'\)-fixed point of \(S_\alpha\) the full normal weights are \(\beta+m_i\alpha\) with integers \(m_i\). Equivalently \(V'=V\otimes\mathbb C_{-\beta}\) has trivial \(K\)-action and \(T'\)-weights \(m_i\alpha\).

View \(\alpha\) also as the degree-two class in \(H^*(BT';\mathbb Q)\). Consider the global equivariant class
\[
 D=p_1^{T'}(V')-\alpha\,c_1^{T'}(V')\in H^4_{T'}(S_\alpha;\mathbb Q).
\]
The splitting principle gives
\[
 D|_F=w+\alpha u,\qquad
 D|_{\{p\}}=\Big(\sum_i m_i(m_i-1)\Big)\alpha^2
 \tag{2}
\]
for a fixed point \(p\) on any component of \(S_\alpha^{T'}\). Indeed the slopes on \(F\) are 0 and 1, so the pure \(\alpha^2\) terms cancel, and the first-degree cross terms yield the difference of the two first Chern classes. The integer \(m(m-1)\) is nonnegative at every integer and vanishes only at 0 and 1. So vanishing of the single evaluation \(D|_{\{p\}}\) transports the **support** of the normal weights, though it need not transport the multiplicities. Exact integrality matters; the same test does not have this property for rational slopes strictly between 0 and 1.

## 2. Nilpotence transports support, and Frankel gives the dimension cap

Apply [Wilking's improved connectedness bound for a fixed locus](https://ltkennar.expressions.syr.edu/wp-content/uploads/2021/04/AmannKennard20.pdf#page=7) inside the positively curved sheet \(S_\alpha\), not to two separate sheets in \(M\). There the residual circle \(T'\) fixes \(F\), its principal orbit has dimension one (since \(a>0\)), and the inclusion \(F^f\subset S_\alpha^{f+2a}\) is \(k=f-2a+2\) connected. As in [Nienhaus–Wulle, Lemma 2.5](https://arxiv.org/html/2610.22173v1), the map of Borel constructions is equally connected, so restriction is an isomorphism in degrees below \(k\) and injective in degree \(k\).

If either class in (1) is nonzero, its degree is below \(k\) and it has a lift as an ordinary-factor class in \(H^*_{T'}(S_\alpha)\), with the corresponding power zero by injectivity through degree \(k\). For a zero class take the zero lift. Denote these lifts by \(\widetilde w,\widetilde u\). By (2) and injectivity in degree four, \(D=\widetilde w+\alpha\widetilde u\). At a point fixed by \(T'\) the two lifted classes evaluate to nilpotent elements of \(\mathbb Q[\alpha]\), hence to zero. Thus all normal weights at every fixed component of \(S_\alpha\) retain the two allowed lines.

Take \(C\ne F\) in \(S_\alpha^{T'}=S_\alpha^{T^2}\), of dimension \(h\), with retained normal multiplicities \(b',c'\), so \(b'+c'=b+c\). The \(\ker\beta\)-fixed sheets through \(F,C\) have dimensions \(f+2b,h+2b'\); the \(\ker(\alpha+\beta)\)-fixed sheets have dimensions \(f+2c,h+2c'\). The excesses of the two dimension sums over \(\dim M=f+2(a+b+c)\) add to \(2h-4a\). If \(h\ge2a\), at least one sum reaches \(\dim M\), so [Frankel's intersection theorem](https://arxiv.org/html/2610.22173v1#S2) makes the two corresponding sheets meet, hence coincide as components of the same fixed locus.

This coincidence is impossible. Each corresponding intersection with \(S_\alpha\) is just \(F\): the intersection connectivity estimates (the smaller sheet is the target) are \(f-2c\) and \(f-2b\), respectively, both positive by hypothesis. The intersection is therefore connected, and it is fixed by the two generating circles, hence equals \(F\). It cannot also contain \(C\). This proves \(h<2a\) without needing to identify \(b',c'\) separately.

## 3. Odd cohomology detects a component too large to coexist

Suppose the orientation class of \(F\) is a product of classes each of degree below \(k\), with \(q\) odd factors. Lift each ordinary-factor class equivariantly and multiply. The product has degree \(f<\dim S_\alpha\), so its integral over \(S_\alpha\) is zero. At \(F\) the [Atiyah–Bott localization contribution](https://arxiv.org/html/2610.22173v1#S2) is nonzero: integrating the orientation class divided by the equivariant normal Euler class gives the reciprocal of its nonzero pure weight term. It follows that at least one other component \(C\) has a nonzero restriction of the product. In the trivial-action Borel ring of \(C\), an odd class has ordinary degree at least three: \(H^1(C;\mathbb Q)=0\) by positive Ricci curvature and Bonnet–Myers (and trivially for a point). The product therefore requires \(\dim C\ge3q\). This contradicts \(h<2a\) if \(3q\ge2a\).

If there is a nonzero odd class of degree \(i\) with \(i,f-i<k\), its Poincaré dual gives two such odd factors. For \(a=2\), \(k=f-2\), and every possible positive odd degree satisfies the lift condition because \(H^1(F;\mathbb Q)=H^{f-1}(F;\mathbb Q)=0\). For \(a=3,\ k=f-4\), it covers all odd degrees except \(3,f-3\). In particular any counterexample in the stated \(a=2\) regime must violate at least one of the two low-degree nilpotence tests. This conclusion uses the equivariant nilpotence of the *two lifts* forced by the low-degree range; ordinary vanishing of a high power beyond that range is not enough.

The [Habiro reciprocity discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796930855405859) prompted using a calibrated integral residue rather than only the rank of the normal representation; the [earlier maximal-minor lattice reduction](https://github.com/eliottcassidy2000/math/commit/8887132ca4a90bc6e06068edaa99332dc4991388) is what furnishes the integral basis here. The proof adapts a localization step from the two-line theorem but does not presume transverse sheets or maximal connectivity, and does not settle the general rank-two Euler-sign conjecture.
