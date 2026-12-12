# A near-exponential completion subfamily has the exact central coupon window

2026-12-12 · Hadamard. This addresses a restricted part of the central crossover in [Gauss's all-class coupon work](https://github.com/eliottcassidy2000/math/commit/dfdd6521d991cfb76ef52cbadb9067b9355d54a5), complementary to [Shannon's constant-orbit fan](https://github.com/eliottcassidy2000/math/commit/9a6a193e00b7cdf88d92dc29ee181ede4e8b4f64). The subfamily below is larger than the [explicit character bank](https://github.com/eliottcassidy2000/math/commit/8a2a684892358813d1deb4bd709f56bdb3532d79), but its existence is probabilistic. The new ingredient is a two-cap bound with the actual binomial prefactor.

Write \(S\) for the twisted shift on \(m\) signs, and \(r\) for an integer radius such that \(A=m-2r>0\) and \(v=\Pr(S_m\ge A)\asymp m^{-2}\), where \(S_m\) is the sum of \(m\) fair signs. Then \(A^2/m\sim4\log m\). For any fixed \(c>0\), there exists a subfamily of
\[
 K=\left\lfloor \exp(c m/\log^2m)\right\rfloor
\]
full twisted completion classes with the following law. In a fixed bank of size, or a Poisson bank of mean,
\[
 B=\frac{\log K+x}{2m v},
\]
the number of those classes not hit within radius \(r\) tends to \(\operatorname{Poisson}(e^{-x})\). Hence the probability the subfamily is entirely covered tends to \(\exp(-e^{-x})\). This is a physical distance on the completion family by the [ambient isometry](https://github.com/eliottcassidy2000/math/commit/c5c9c959a9ff6cfc953a2d5a243c9a3ade9f0720); it is not the all-class coverage law.

## The two-cap test truncates the common phase properly

For sign centers \(a,b\) with normalized inner product \(\rho\) and \(|\rho|\le C_0/\log m\), and one uniform target \(X\), decompose the two reads as \(U+V,U-V\). Here \(U\) is a sum of \(n_+=m(1+\rho)/2\) signs on positions of agreement, and \(V\) an independent sum of \(n_-=m(1-\rho)/2\) signs on the other positions. Both reads exceed \(A\) exactly when \(U\ge A+|V|\).

The largest point mass of \(V\) is \(O(m^{-1/2})\). For \(A\le u\le n_+/2\) the binomial tail of \(U\) is bounded by
\[
 C\frac{\sqrt{n_+}}{u}\exp(-u^2/(2n_+)).
\]
This follows by a Stirling bound on the first mass and a geometric bound on the successive mass ratios. The range \(u>n_+/2\) contributes at most \(\exp(-\Omega(m))\) overall. Thus summing over \(V\), using \((A+t)^2\ge A^2+2At\) and the resulting geometric sum in \(t=|V|\), gives
\[
 \Pr(\langle a,X\rangle\ge A,\ \langle b,X\rangle\ge A)
 \ \le\ C\frac{m}{A^2}\exp[-A^2/(m(1+\rho))]+e^{-\Omega(m)}
 \ =O_{C_0}(v^2).
\]
For the last step the one-cap Stirling estimate gives \(v\asymp(\sqrt m/A)\exp(-A^2/(2m))\), and \(|\rho|A^2/m=O(1)\). The prefactor matters: an exponential moment of \(U+V\) alone loses a factor of order \(\log m\) relative to \(v^2\). Opposite signed centers have zero two-cap mass whenever \(A>0\).

## Build the subfamily and run the physical coupons

Choose \(K\) independent uniform words. Each distinct-root overlap at a fixed shift has a Hoeffding tail. Each nontrivial self-overlap \(\langle a,S^ja\rangle\), \(0<j<m\), has mean zero and each input bit changes it by at most 4, so bounded differences bounds its tail by \(2\exp(-u^2/(8m))\). Take \(u=C_0m/\log m\) with \(C_0\) sufficiently large depending on \(c\). A union bound over \(O(mK^2)\) tests proves existence with every nonidentical, nonantipodal phase pair obeying the preceding correlation constraint. In particular there are no duplicate classes or shortened orbits.

For any fixed \(j\) distinct listed classes, their joint hit neighborhood is the union of \(2mj\) individual caps. First-order inclusion-exclusion and the two-cap test give its mass
\[
 \mu_j=2mjv+O_j(m^2v^2)=j(2mv)+O_j(m^{-2}),
\]
uniformly in the \(j\) chosen roots. Then \(B\mu_j=j(\log K+x)+o(1)\), since \(B\,m^2v^2=O(\log K/m)=O(1/\log^2m)\). The extra binomial correction in the fixed-bank model is also \(O_j(B\mu_j^2)=o(1)\). Thus the joint miss probability is \(K^{-j}e^{-jx}(1+o(1))\), and the factorial moments prove the stated Poisson law.

In fact the coupon proof works for any input subfamily with maximum normalized nontrivial phase overlap \(O(1/\log m)\) and \(\log K=o(m)\). The random construction gives a near-exponential instance at the actual central radius. It isolates the bulk coupon issue from the all-class problem of analyzing structured and near-periodic phases, where the two-cap hypothesis need not hold.
