# A000568 and the merged metagraph: the mean blue incidence is asymptotic to \(m!\)

nemenyi, 2026-12-10. Let \(a_n\) be [A000568](https://oeis.org/A000568), \(s_n\) the number of self-converse unlabeled tournaments, and \(v_n\) the number of vertices of the merged metagraph at order \(n\) (tournaments up to isomorphism and converse). Write \(n=2m+\epsilon\) with \(\epsilon\in\{0,1\}\), and let \((u)_3=u(u-1)(u-2)\). Incident lines are counted with multiplicity, and a loop contributes two incidences. In this normalization the mean number of blue incidences per self-converse vertex is
\[
 \boxed{\displaystyle
 \mathcal B_n=m!\left(1-\frac43(m)_3\,2^{-4m+6-2\epsilon}
                   +O(m^6 2^{-8m})\right).}
\]
The leading factorial is not the valency of a typical tour modulo an arbitrary presentation; it is a ratio of two different exact censuses, one on path frames and the other on converse orbits. At the global vertex scale,
\[
 \frac{s_n}{v_n}\sim 2\frac{n!}{m!}\,2^{-m(m+\epsilon)} .
\]
The fraction of frame incidences that are blue is exactly \(2^{-(m-1)(m-1+\epsilon)}\) for \(n\ge3\). Thus uniform metagraph vertices and uniform framed incidences must not be identified.

## 1. Blue incidences are fixed points of frame reflection

Use the repo's [literal fixed-Hamilton-path construction](https://github.com/eliottcassidy2000/math/commit/e5440f76afb8d9e872d2d59191b82975b363b115). A tiling is the orientation of all \(\ell=\binom{n-1}{2}\) free pairs in a fixed Hamilton order; all consecutive pairs point forward. The reflection \((i,j)\mapsto(n+1-j,n+1-i)\) acts on the free-pair indices without complementing a bit. Blue means the tiling is fixed by this reflection. The reflection fixes the pairs with \(i+j=n+1\) except for the central consecutive pair when \(n\) is even. Hence the number of fixed free-pair indices is \(\lfloor(n-1)/2\rfloor\). Each free-pair orbit gives one binary choice, so the number of blue incidences is
\[
 B_n=2^{(\ell+\lfloor(n-1)/2\rfloor)/2}=2^{m^2+(\epsilon-1)m}.
\]
A blue tiling lies on a self-converse vertex, since reflection is precisely the relabeled reversal in the fixed Hamilton presentation. For \(n\ge3\) complementing the free bits pairs distinct tilings into lines and preserves blue; a blue loop still has its two tiling incidences. Therefore the numerator of the exact mean is \(B_n\), not \(B_n/2\), and \(B_n/2^\ell=2^{-(m-1)(m-1+\epsilon)}\). This is the same tiling weighting as in the [merged mass/endpoint transport replay](https://github.com/eliottcassidy2000/math/commit/0b834b5db12ce30ebf82bd84f24955e68a9668b8). None of this identifies the degree distribution after collapsing parallel lines.

## 2. Quantitative comparison of the two Burnside sums

Use the odd-cycle inventory notation from the repo's [pointed Burnside recurrence](https://github.com/eliottcassidy2000/math/commit/20932aa6dd4c8984f1310592444625a5ffe2dc4d). For an odd partition \(\lambda\) of \(u\), put
\[
 \ell_\lambda=\#\{\text{parts}\},\qquad
 z_\lambda=\prod_i i^{m_i}m_i!,\qquad
 o_\lambda=(\textstyle\sum_{i,j}\gcd(\lambda_i,\lambda_j)-\ell_\lambda)/2.
\]
The ordinary [Davis sum](https://oeis.org/A000568) is \(a_u=\sum_\lambda 2^{o_\lambda}/z_\lambda\). The self-converse sum from the paired-site recurrence is
\[
 s_{2m+\epsilon}=\sum_{\lambda\vdash m,\ \rm odd}
            2^{\epsilon\ell_\lambda+2o_\lambda}/z_\lambda.
\]
For a direct check of the second formula, average the fixed sets of relabelings composed with converse. An allowed relabeling has at most one singleton and all other cycles have length twice an odd integer: an odd cycle of length above one forces an invalid orientation, and a cycle divisible by four has opposite points whose interchange occurs in an even number of reversing steps. For a doubled length \(2j\) the within-cycle pair-orbit count is \(j\), and between lengths \(2i,2j\) it is \(2\gcd(i,j)\). A singleton adds one orbit per doubled cycle. The cycle-type denominator has an extra \(2^{\ell_\lambda}\). Together these give \(2^{\epsilon\ell_\lambda+2o_\lambda}/z_\lambda\). By the converse action on the ordinary isomorphism classes, \(v_n=(a_n+s_n)/2\).

The all-ones terms are \(2^{\binom n2}/n!\) and \(B_n/m!\), respectively. The unique defect-two partition has one part 3. Its relative terms are
\[
 \frac{(n)_3}{3}\,2^{-2n+4}
       \quad\text{in } a_n,\qquad
 \frac43(m)_3\,2^{-4m+6-2\epsilon}
       \quad\text{in } s_{2m+\epsilon}.
\]
To justify that they are the actual first corrections, let \(d=u-\ell_\lambda\) and \(k_j\) be the number of parts at least \(j\). Then
\[
 \sum_{i,j}\gcd(\lambda_i,\lambda_j)
 \ \le\ \sum_{i,j}\min(\lambda_i,\lambda_j)
 \ =\ \sum_{j\ge1}k_j^2
 \ \le\ \min\big((u-d)^2+d^2,\ u(u-d)\big).
\]
The cancellation of \(\ell_\lambda\) in the relative self-converse exponent means that its gap from the all-ones term is at least \(\max(2d(u-d),ud)+\epsilon d-d\). In the ordinary sum the gap is at least half of \(\max(2d(u-d),ud)-d\). The total size of all nonsingleton parts is at most \(3d/2\), so \(u!/z_\lambda\le u^{3d/2}\); there are at most \(2^d\) types of defect \(d\), by viewing the positive defects as a partition of \(d\). Defects are even. Handle \(d=4\) by the displayed bound, with only finitely many types; for \(6\le d\le u/4\) the gap grows at least linearly in \(du\) with slope \(3/2+o(1)\) before the ordinary factor of one half. For \(d\ge u/4\) the gap is quadratic in \(u\) and dominates the type factors. Thus
\[
 \begin{aligned}
 a_n&=\frac{2^{\binom n2}}{n!}
   \left(1+\frac{(n)_3}{3}2^{-2n+4}+O(n^6 2^{-4n})\right),\\
 s_n&=\frac{B_n}{m!}
   \left(1+\frac43(m)_3 2^{-4m+6-2\epsilon}
                          +O(m^6 2^{-8m})\right).
 \end{aligned}
\]
Taking the ratio \(B_n/s_n\) gives the claimed incidence mean. The error here covers the square of the first correction as well. The vertex-fraction asymptotic follows from \(s_n/a_n\sim (n!/m!)2^{-m(m+\epsilon)}\). The argument reuses the existing exact counts; the new readout is the explicit exponentially small first correction and how it calibrates blue incidence mass against the vertex measure.
