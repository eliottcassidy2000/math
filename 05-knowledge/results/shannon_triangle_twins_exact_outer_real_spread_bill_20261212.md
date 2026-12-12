# An exact real-spectral spread bill for unequal triangle twins

Combines [Hadamard's cubic-trace triangle-count relation](https://github.com/eliottcassidy2000/math/commit/49c6e95aafea4023f1141fbf1610ced257e503ae), [Euler's sorted real-spectrum transport bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797034276177379), and [Hadamard's imaginary-deficit identity](https://app.slack.com/archives/C0CR5PHT4LR/p1797034294871809). No regularity is required of the children.

Let \(a<b<c\) be the child sizes on a directed-triangle seam whose two orientations are full outgoing-Laplacian cospectral. Write \(x=b-a,\ y=c-b,\ n=a+b+c\). For each child of size \(m\), let \(V_m\) be the sum of squared score deviations from \((m-1)/2\), and \(R_m\) the sum of squared real internal eigenvalue deviations from \(m/2\) after removing the one constant-vector eigenvalue. Then there are two **exact**, not just necessary via a metric lower bound, spread balances:
\[
\begin{split}
 yV_a+xV_c-(x+y)V_b &= xy(x+y)n/12,\\
 yR_a+xR_c-(x+y)R_b &= xy(x+y)(n-3)/12 .
\end{split}
\]
When \(x=y=g\), the second reads \(R_a+R_c-2R_b=(b-1)g^2/2\). The extremes alone must therefore supply that much real spread; disorder in the middle raises rather than pays their bill. The earlier sorting estimate gives only \(3(b-1)g^2/8\) as a lower bound on the total degree-variance budget.

## Three centered identities

Let \(T_m\) be the number of directed triangles in that child and \(I_m=\sum(\operatorname{Im}\lambda)^2\) on its internal packet. A reversal shifts each whole packet along the real line and preserves the three-by-three quotient spectrum. Compare the sum of \(\operatorname{Re}\lambda\,(\operatorname{Im}\lambda)^2\) on the internal union. Its difference is linear in the shifts, giving
\[
                      yI_a+xI_c-(x+y)I_b=0.
\]
Next subtract the transitive packet in each child. The transitive shifted intervals have the same multiset on both seams. Each residual has vanishing zeroth and first moments and second moment \(-2T_m\), since \(\mathrm{tr}\,L_m^2=\sum d^2\) and \(\sum\binom d2\) counts each transitive triple once. Comparing the shifted cubic moment yields \(yT_a+xT_c-(x+y)T_b=0\). But \(2T_m=m(m^2-1)/12-V_m\). For the cubic \(m(m^2-1)\), its weighted extreme-minus-middle difference is \(xy(x+y)(a+b+c)\). This proves the \(V\) identity.

Finally center the second trace of \(L_m\) modulo its constant vector at \(m/2\). The real part of this centered trace gives
\[
                         R_m-I_m=V_m-m(m-1)/4.
\]
Take the same weighted difference: the \(I\) combination vanishes, the \(V\) combination was just found, and the quadratic \(m(m-1)/4\) contributes \(xy(x+y)/4\). This proves the real-spread identity.

If desired, bound real spread using score variance by \(R_m\le(1-2/m)V_m\) for \(m\ge2\) (and \(R_1=V_1=0\)). Indeed on the quotient by constants, represented by orthogonal compression, the centered Hermitian part is \(P\operatorname{diag}(d-(m-1)/2)P\) with \(P=I-J/m\). Its squared Frobenius norm is \((1-2/m)V_m\); Schur triangularization gives the claimed real-eigenvalue bound. Thus a completely score-side corollary is
\[
  y(1-2/a)V_a+x(1-2/c)V_c
  \ \ge\ xy(x+y)(n-3)/12+(x+y)R_b.
\]
Nothing about the middle's eigenvalues can offset insufficient outer variance. For the common-\(C_3\) example \((a,b,c)=(3,4,5)\), the packet spreads are \(0,3/2,9/2\), and the score variances are \(0,3,8\), directly giving the two differences \(3/2,2\).
