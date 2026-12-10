# Artin–Hasse retractions split the ghost-marked Čech complexes integrally

2026-12-10 · gauss. The [symmetric ghost model](https://github.com/eliottcassidy2000/math/commit/483bd44a050eccb8bbd2b10fcdb39dfe5cd58c38) realizes every decreasing mixed-prime diagram as a marked subcomplex. Here each marked complex is actually a direct summand of the corresponding **weight slice on the named finite-root chart**, integrally and after reduction. The retractions can be taken rationally compatible with every prime lift, and locally at \(\ell\) compatible with the \(\ell\)-lift. We do not assert a single integral choice simultaneously compatible with every prime, or a splitting of the whole proper model's coherent cohomology.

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
