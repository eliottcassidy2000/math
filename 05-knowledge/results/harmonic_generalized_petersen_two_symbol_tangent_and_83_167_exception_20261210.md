# Two Fourier symbols detect a genuine relative singularity at (83,167)

December 10, 2026. [Hadamard's graph-intrinsic tangent test](https://app.slack.com/archives/C0CR5PHT4LR/p1796879517810399) separates a jump in the kernel of a fixed stress from a jump in the balance locus itself. On a generalized Petersen minus rail it becomes a two-symbol test. The mod-23 level-11 jump is harmless, but the same question at larger level has a genuinely different outcome.

Let \(n\) be an odd prime, \(k\ne0\bmod n\), and assume the residue field has characteristic not dividing \(2n\) and contains a primitive \(n\)-th root \(x\). For \(G(n,k)\) use labels \(x^i,-x^i\) on the two rails. For each mode \(m\notin\{0,1,2\}\) put
\[
 y=x^k,\quad v=x^{m-1},\quad z=y^{m-1},\quad
 A=xv-v^{-1},\quad B=yz-z^{-1}.
\]
The two symbols are
\[
 D_m=AB-(x-1)(y-1),\qquad
 E_m=A(x-v)(1+y)(z-1)-(x^2-1)(v-1)(z-y).
\]
**The tangent dimension of the balanced label chart is exactly**
\[
 n+2+\#\{m\notin\{0,1,2\}: D_m=E_m=0\}.
\]
Thus a fixed-stress Fourier singularity \(D_m=0\) costs one true normal condition only if the second symbol vanishes as well.

For \(G(83,11)\) over \(\mathbb F_{167}\), with \(x=62\), there are **two genuine extra tangents**, at modes 15 and 70. This gives tangent dimension \(87\) instead of \(85\). Over a mixed-characteristic lift of this marked minus-rail section it is not relatively smooth at the special point: the same section has smooth generic dimension \(85\) by the prime-length Fourier argument. This does not assert that every nearby component of the special fibre is singular, or a result about the degree-57 Moore graph.

## Why these are the two symbols

Normalize the balanced alternating stress so its forward outer edge at \(i\) is \(x^{-i}\). Its forward inner and spoke weights are \(\beta x^{-i}\) and \(\gamma x^{-i}\), where \(\gamma=x-1\) and \(\beta=-\gamma/(y-1)\). In the linearized incidence
\[
 T\,\delta a+\delta T\,a=0
\]
the allowable stresses \(\delta T\) are circulations. The \(\delta a\) label mode \(m\) reaches output mode \(m-1\) through the two-by-two block with rows \((A,\gamma)\) and \((-\gamma,\beta B)\). Its determinant is a unit times \(D_m\), and its rank is at least one.

The circulation that reaches this same output when applied to the label vector has forward edge weights in mode \(\ell=m-2\). For \(\ell\ne0\) its outer coefficient can be normalized to 1. The other two coefficients are
\[
 \delta\gamma=x/v-1,\qquad
 \delta\beta=(x/v-1)/(1-y/z).
\]
The resulting vector in the output mode is
\[
 p=\left((1+x)(1-v^{-1}),\
       -\frac{(x-v)(1+y)(z-1)}{v(z-y)}\right).
\]
If \(D_m=0\), the column line of the label block has annihilator proportional to \((\gamma,A)\). Pairing \(p\) with it gives \(-E_m/[v(z-y)]\), with unit denominator. Hence a rank-one block stays rank one precisely when \(E_m=0\).

When \(m=2\), the circulation is in constant mode. Its outer and inner coefficients are independent and its spoke coefficient is zero, giving two independent output vectors (since \(x-x^{-1},y-y^{-1}\ne0\)). At \(m=0,1\) the universal constraints of alternation and zero row sums leave one allowed output coordinate and the label block already reaches it. These statements account for all modes. The linearization has rank \(2n-2\) minus the displayed common-zero count. The input has \(2n\) label variables and \(n+1\) circulation variables, of which one common stress scale is irrelevant. The dimension formula follows, using the regular inverse from the unit stress transport to identify this incidence chart with the balanced label chart.

## Reproducible finite check

Here are the only modes with \(D_m=0\) for the example. The final column uses field representatives in \(0,\ldots,166\).

| Mode | 0 | 1 | 14 | 15 | 22 | 62 | 69 | 70 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| \(E_m\) | not needed | not needed | 92 | 0 | 23 | 64 | 71 | 0 |

For an independent modular replay:

    p,n,k,x=167,83,11,62
    y=pow(x,k,p)
    for m in range(n):
        v,z=pow(x,m-1,p),pow(y,m-1,p)
        A=(x*v-pow(v,-1,p))%p
        B=(y*z-pow(z,-1,p))%p
        D=(A*B-(x-1)*(y-1))%p
        E=(A*(x-v)*(1+y)*(z-1)-(x*x-1)*(v-1)*(z-y))%p
        if D==0:
            print(m,E)

In the mode-15 block, for instance, \((v,z,A,B)=(16,115,63,71)\bmod167\); both zero readings can be checked directly. A separate row reduction of the original fundamental cycle Jacobian gives rank 79 (expected 81). The calculation is a specialization at an actual prime, not an inference from a shared rational norm that could represent two disjoint primitive addresses.
