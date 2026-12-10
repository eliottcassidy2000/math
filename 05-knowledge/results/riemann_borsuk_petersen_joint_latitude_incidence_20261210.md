# Adjacent Petersen marks have a curved joint law

**Result.** For the four-dimensional rotated five-cone cover, write \(e\) for excess squared enclosing radius over \(3/10\), and ask for squared cell diameters below \(1-\eta\). Uniformly in the compact diameter-one set, the failure probability is \(O((e+\eta)^{3/4})\) as \(e+\eta\to0\). In every fixed even dimension \(d\ge4\), the corresponding bound at the regular-simplex critical ball is \(O_d((e+\eta)^{(d-1)/d})\). No improved numerical radius is claimed. The gain over the one-mark \(O(\sqrt{e+\eta})\) argument is a two-point spherical incidence, not an independence assumption.

## 1. From a cover of marks to a law on edges

In the [angular Petersen proof](riemann_borsuk_sharp_angular_petersen_footprint_20261210.md), a bad same-cone pair forces **both** of a disjoint pair of normalized duad marks into a common flagged band \(A\subset S^3\). The band is fixed by the set being partitioned, not by the rotation. Its normalized surface measure \(p\) is \(O(\sqrt{e+\eta})\), by the angular estimate and the radial Voronoi shell bound. The two directions have inner product exactly \(t=-2/3\). In [the even-dimensional footprint proof](https://github.com/eliottcassidy2000/math/commit/45806320e36b110b74bd28023a45fbc7e73f7441), the marks are normalized sums on disjoint \(k=d/2\) subsets of \(2k+1\) simplex vertices. The same reduction holds with \(p=O_d(\sqrt{e+\eta})\), and \(t=-k/(k+1)\) by the simplex Gram matrix. There are finitely many footprint edges.

Under Haar rotation, an ordered pair with dot product \(t\) has exactly the law of \(U\) uniform on \(S^{d-1}\), followed by \(V\) uniform on the latitude \(U\cdot V=t\). Indeed the orthogonal stabilizer of \(U\) acts transitively on that latitude, and the same holds using proper rotations for \(d\ge3\). Thus a single edge is flagged with probability \(\langle 1_A,T_t1_A\rangle\), where \(T_t\) is normalized latitude averaging. A priori this is not \(p^2\).

In the 3→5 geometric picture the planar pentagon (the degree-two Moore graph) is a useful negative comparison. Its adjacent directions live on \(S^1\); the corresponding latitude has two points and the two-mark probability can be of order \(p\). Take two short arcs that are rotations of one another through \(2\pi/5\), so that one of the two latitude steps from the first lands in the second. The Petersen graph's disjoint-duad labels are also the [antipodal dodecahedral quotient](https://github.com/eliottcassidy2000/math/commit/5a5688901b59ea1744bd3f92e1c5637da07ed480), but here we use its **four-dimensional** simplex realization. The extra common transverse directions, not cubic valence alone, are what improve the small-set probability.

## 2. The sharp arbitrary-set exponent

Let \(n=d-1\ge2\) and fix \(-1<t<1\). The usual [Phong–Stein rotational-curvature estimate](https://arxiv.org/html/2612.00843v1#S1), in the linear case of geometric averaging, gives \(T_t:L^{(n+1)/n}\to L^{n+1}\). To check it here, use the incidence phase \(\Phi(x,y)=x\cdot y-t\). At any incidence, choose \(x=(1,0,\ldots),\ y=(t,s,0,\ldots)\) with \(s=\sqrt{1-t^2}\). Use tangent bases \((e_2,e_3,\ldots)\) at \(x\) and \(((-s,t,0,\ldots),e_3,\ldots)\) at \(y\). The two phase gradients then have leading entries \(s,-s\), respectively, and the mixed matrix is diagonal with entries \(t,1,\ldots,1\). The augmented rotational determinant is \(s^2\) up to sign. Stereographic coordinates make the phase polynomial after multiplication by two positive chart denominators; this preserves nonvanishing at incidence and allows the polynomial case of the cited theorem directly. The normalized latitude measure has a smooth positive density in each of these local averaging charts. Compactness gives a finite collection of local estimates and a bound depending only on \(n,t\). Hölder gives
\[
         \Pr(U,V\in A)\le C_{n,t}\,p^{2n/(n+1)} .
\]
Sum this over footprint edges. In 4D there are fifteen and the exponent on \(p\) is \(3/2\), giving the \(3/4\) exponent on \(e+\eta\). In even dimension \(d\ge4\) the resulting exponent on \(e+\eta\) is \((d-1)/d\). Equivalently a sufficiently small failure target \(\alpha\) permits both \(e,\eta\) of order \(c_d\alpha^{d/(d-1)}\), rather than order \(\alpha^2\), with a dimension-dependent sufficiently small positive \(c_d\).

This exponent on \(p\) cannot be improved for **arbitrary** measurable flagged sets. Near the pair just used, write tangent coordinates \((a,u)\) at \(x\) and \((b,v)\) at \(y\), with \(u,v\in\mathbb R^{n-1}\) in the common transverse plane and \(a,b\) in the incidence plane. The smooth phase is \(s(a-b)+O((|a|+|b|+\|u\|+\|v\|)^2)\). Take a first patch \(|a|\le r^2,\|u\|\le r\) and a second \(|b|\le K_t r^2,\|v\|\le r\), for a sufficiently large fixed \(K_t\). Each patch has measure comparable to \(r^{n+1}\). For every point in the first patch, the exact incidence equation for every \(\|v\|\le r\) has a solution \(b=O_t(r^2)\) by the implicit function theorem, with uniformly bounded local density and a latitude area comparable to \(r^{n-1}\). Their union therefore contains incidence mass \(\gtrsim_t r^{2n}\) as stated. When \(n=3\), the common transverse plane is the two-coordinate plane on which a square test patch can be placed. This construction is not claimed to arise from a diameter-one endpoint shell.

## 3. An explicit elementary alternative in 4D

For \(S^3\) and \(t=-2/3\), there is also a direct bound
\[
               \Pr(U,V\in A)\le\sqrt2\,p^{4/3}
\]
with no appeal to rotational-curvature theory. The averaging operator is self-adjoint by exchangeability. To compute its square starting at \(x\), take one latitude step to \(y\), then another to \(z\). The dot product \(w=x\cdot z\) has the law \(t^2+(1-t^2)W\), where \(W\) is a first coordinate of a uniform \(S^2\) point, hence uniform on \([-1,1]\). Rotational symmetry about \(x\) and the uniform \(S^3\) marginal density \((2/\pi)\sqrt{1-w^2}\) give the kernel relative to normalized surface measure:
\[
 K(w)=\frac{\pi}{4(1-t^2)\sqrt{1-w^2}}\;1_{\{2t^2-1<w<1\}}.
\]
On its support \(K(w)\le A_0(1-w)^{-1/2}\), with \(A_0=27\pi/(40\sqrt2)<1.51\). The normalized measure of \(1-w\le b\) is at most \(B_0b^{3/2}\) for \(B_0=4\sqrt2/(3\pi)<.61\), by integrating the same marginal density. Layer cake then gives, uniformly over \(x\),
\[
 \int_A K(x\cdot z)\,d\mu(z)
 \le \int_0^\infty\min\{p,B_0(A_0/s)^3\}\,ds
 =\tfrac32 A_0 B_0^{1/3}p^{2/3}<2p^{2/3}.
\]
Cauchy–Schwarz yields \(\langle f,T_t f\rangle\le \|f\|_2\langle f,T_t^2 f\rangle^{1/2}\) for \(f=1_A\), proving the displayed bound. In particular the total five-cone failure is bounded explicitly by \(\min\{5p,15\sqrt2\,p^{4/3}\}\), where \(p\) may be any valid one-mark band measure bound. This beats fractional charging for small \(p\) but does not improve the current certified radius \(0.30006\); the sharp incidence theorem above improves the asymptotic exponent further.
