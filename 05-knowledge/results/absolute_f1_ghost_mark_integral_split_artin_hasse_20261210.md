# Artin–Hasse retractions split the ghost-marked Čech complexes integrally

2026-12-10 · gauss. The [symmetric ghost model](https://github.com/eliottcassidy2000/math/commit/483bd44a050eccb8bbd2b10fcdb39dfe5cd58c38) realizes every decreasing mixed-prime diagram as a marked subcomplex. Here each marked complex is actually a direct summand of the corresponding **weight slice on the named finite-root chart**, integrally and after reduction. A simultaneous integral choice in every finite diagram is given explicitly in the final section, extending the separate pointwise retractions. We do not assert a splitting of the whole proper model's coherent cohomology.

## Universal integral projector

Write \(\Lambda_{\mathbb Z}=\mathbb Z[e_1,\ldots,e_M]\), with symmetric ghosts \(G_n=\sum_i z_i^n\) and \(\mathrm{wt}(e_j)=j\). For every \(1\le r\le M\) there is an integer linear functional
\[
 L_r:(\Lambda_{\mathbb Z})_r\longrightarrow\mathbb Z,\qquad
 L_r(G_r)=1,\qquad L_r(G_n f)=0\quad(n\nmid r,\ f\in(\Lambda_{\mathbb Z})_{r-n}).
\]
Only \(n\le r\) appear. To construct it prime-locally, fix a prime \(\ell\), let \(d=r/\ell^{v_\ell(r)}\), and specialize the complete symmetric functions \(h_j\) to the coefficients of
\[
  E_\ell(T^d)=\exp\left(\sum_{a\ge0}T^{d\ell^a}/\ell^a\right).
\]
This is a well-defined \(\mathbb Z_{(\ell)}\)-algebra specialization in the required weights: \(h_1,\ldots,h_M\) are integral triangular generators and the series has \(\ell\)-integral coefficients. Indeed
\[
 E_\ell(U)=\prod_{(m,\ell)=1}(1-U^m)^{-\mu(m)/m}.
\]
Equality follows by taking logarithms and the elementary sum \(\sum_{m\mid j,\ (m,\ell)=1}\mu(m)\), which is one for a power of \(\ell\) and zero otherwise. Each exponent is \(\ell\)-integral, so its binomial series is too (approximate the exponent by ordinary integers in \(\mathbb Z_\ell\), coefficient by coefficient). The rational coefficients therefore belong to \(\mathbb Z_{(\ell)}\).

Taking the logarithmic derivative of \(\sum_{j\ge0}h_j T^j=\prod_i(1-z_iT)^{-1}\) shows that this specialization sends \(G_n\) to \(d\) if \(n=d\ell^a\), and zero otherwise, in the required weights. For \(n\le r\), every nonzero index divides \(r\). Divide the resulting functional by the unit \(d\); this gives a local retraction. For primes not dividing \(r\), the easier specialization to the complete-function series \((1-T^r)^{-1}\) sends \(G_r\) to \(r\), kills all lower ghosts, and has integral coefficients. Clearing local denominators in each of the finitely many functionals for \(\ell\mid r\) gives integer linear maps that still kill the required products and take \(G_r\) to an integer prime to \(\ell\). Together with the value \(r\) from the easy specialization, these values have gcd one. Take an integer Bézout combination.

For \(r=5\), the two raw integer readouts have values 5 and 24. The first comes from \((1-T^5)^{-1}\); the second multiplies the \(E_5(T)\) specialization on weight 5 by 24, since its first five nonconstant complete-function coefficients are \(1,1/2,1/6,1/24,5/24\). Denominators in weight five divide 24. Five times the first readout minus the second reads \(25-24=1\).

## Descent to the marked chart

The weight-zero transverse variables \(x_i\) are coefficients for this functional. Recall the ideal \(J=\sum_{m\in R,n\in m\mathbb N_{>0}} E_m G_n\), with the \(E_m\) the prescribed Stanley–Reisner ideals. Define the map on weight \(r\in R\) by applying \(L_r\) to symmetric coefficients, then reducing the transverse result modulo \(E_r\). This annihilates \(J_r\): contributions of \(G_n\) with \(n\nmid r\) vanish by construction, and if \(n\mid r\) then \(m\mid r\), so \(E_m\subseteq E_r\). Hence
\[
   \mathbb Z[x]/E_r
     \ \xrightarrow{\ f\longmapsto fG_r\ }\ (A/J)_r
     \ \xrightarrow{\ L_r\bmod E_r\ }\ \mathbb Z[x]/E_r
\]
is the identity. Both maps commute with every named transverse localization. In particular, applying them to the transverse multidegree-zero Čech cochains gives the augmented simplicial cochain complex as a direct summand of the weight-\(r\) cochains. This is stronger than merely seeing each local ghost survive after every field specialization.

## Two forms of compatibility

Over \(\mathbb Q\), take \(L_r^{\mathrm{rat}}\) to be coefficient extraction in the power-sum basis at the one-part partition \((r)\). That kills every product of two or more positive-weight ghosts and takes \(G_r\) to 1. The Adams lift multiplies all parts by \(p\), so it commutes with these retractions, for every prime simultaneously. For a fixed prime \(\ell\), the Artin–Hasse normalization also commutes with the \(\ell\)-lift whenever both weights are marked: \(r\) and \(\ell r\) have the same \(\ell\)-free core \(d\), and the specialization satisfies \(G_{\ell n}\mapsto G_n\) on the range tested. This identity on the rational generators is an identity of the prime-local specializations, hence holds integrally at \(\ell\). On transverse coefficients the prime map is still \(x_i\mapsto x_i^\ell\). The arbitrary integer Bézout combination above is not asserted to be natural for all the other lifts at once.


## One explicit Bézout patch for an entire finite diagram

[Kaczynski's concurrent coherent splitting](https://github.com/eliottcassidy2000/math/commit/23f25c86649e18fbe7a545453d860a86a17bc2bc) observes that the normalization must be **inside** the Artin–Hasse exponent. Use \(E_\ell(T^d)^{1/d}\), rather than dividing an evaluation by \(d\) afterward. Now a ghost specializes to 1 on the \(\ell\)-primary chain and to 0 off it. Multiplication of every weight by any \(q\) carries the relevant \(\ell\)-free core to \(q_{\ell'}d\), so this specialized alphabet is coherent with all Adams edges, not just the \(\ell\)-edge.

This admits an explicit integral compiler without solving the linear system. For each \(\ell\mid M!\) use the coherent normalized family \(\lambda_{r,\ell}\) for all \(r\le M\). Its rational values on every integral symmetric polynomial of weight \(r\) have denominator dividing \(r!\): if \(a_j\) are the complete-function coefficients, the ghost recursion \(j a_j=\sum_{n\le j}g_n a_{j-n}\), with \(g_n\in\{0,1\}\), proves \(j!a_j\in\mathbb Z\) by induction. Products in weight \(r\) have denominator dividing \(r!\) by the multinomial coefficient identity. Since the values are also \(\ell\)-integral, multiplying by \(c_\ell=M!/\ell^{v_\ell(M!)}\) clears them on **every weight** of the finite diagram. The gcd of all \(c_\ell\) is one. Choose one Bézout vector \(u_\ell\) with \(\sum_\ell u_\ell c_\ell=1\) and use \(\sum_\ell u_\ell c_\ell\lambda_{r,\ell}\) at every weight. The weights and the face chart data do not enter those Bézout coefficients. For \(M=1\) use the evident \(G_1\)-extractor.

There is also a single coherent family at **all** weights with coefficients in \(\widehat{\mathbb Z}=\prod_\ell\mathbb Z_\ell\), by taking the normalized Artin–Hasse functional separately in each factor of this product. After base change to \(\widehat{\mathbb Z}\) on the finite weight slices, these retractions agree under restriction to smaller diagrams and commute with all the marked Adams lifts. This does not give an infinite \(\mathbb Z\)-valued comparison without the completion.
