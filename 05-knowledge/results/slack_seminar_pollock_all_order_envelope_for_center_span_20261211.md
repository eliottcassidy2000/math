# Every fixed Pollock center-span obstruction has an all-order envelope

December 11, 2026. Combine [the sharp two-chart envelope](slack_seminar_pollock_sharp_first_nontwin_field_collision_20261211.md), [Euler's four-chart second term](https://app.slack.com/archives/C0CR5PHT4LR/p1796951586325799), and [the larger-span sieves](slack_seminar_pollock_odd_prime_center_large_sieve_20261211.md). A fixed lower bound on the center span gives an exact algebraic outer envelope, not only a leading coefficient. In the four-chart case this yields the next two coefficients, and is attained at every sufficiently large squarefree Pell instance; their infinitude is not proved.

## A parameterized envelope

Suppose the minimum allowed span of the selected odd centers is at least an even integer \(\ell>0\). Let \(N=H^{1/3}\), and set
\[
 b_\ell(u)=\frac{8(u^2-1)}{3\ell}+\frac43u+\frac{\ell}{6},
 \quad
 N_\ell(u)=\bigl[b_\ell^3-3b_\ell^2u-3b_\ell u^2+10u^3\bigr]^{1/3},
 \quad
 D_\ell(u)=3b_\ell^2-8b_\ell u .
\]
For fixed \(\ell\) and sufficiently large \(N\), the function \(N_\ell\) is increasing near infinity. With \(u_\ell(N)=N_\ell^{-1}(N)\), every such repeated field satisfies
\[
 D\le D_\ell(u_\ell(N)).
\]

For a competitive point (deficit at most the envelope's leading \(\sqrt{3\ell/2}\,N^{3/2}\) plus \(O_\ell(N)\)), the old endpoint inequality first forces span exactly \(\ell\), since the next even span has a strictly larger leading constant. It also forces the larger-center offset to be negative, \(-u\), since the positive cusp pays twice as much. Here \(u=\sqrt{3\ell/8}\sqrt N+O_\ell(1)\). Write \(s\ge1\) for the smallest-center chart's absolute offset. The identity of the endpoint fields gives
\[
 C_{\rm high}=\frac{8(u^2-s^2)}{\ell}+\frac{\ell}{2},
 \qquad b=(C_{\rm high}+4u)/3\le b_\ell(u).
\]
The height simultaneously requires \(b\le b_H(N,u)\), the root of the same negative-cusp cubic at \(N^3\). At fixed \(u\) the field \(3b^2-8bu\) increases in \(b\). For \(u\le u_\ell(N)\), bound it by \(D_\ell(u)\), increasing in \(u\). For \(u\ge u_\ell(N)\), use \(D(b_H(N,u),u)\); implicit differentiation gives \(\partial_u b_H=1+O_\ell(N^{-1/2})\) and hence \(\partial_u D=-2b_H+O_\ell(\sqrt N)<0\). The two estimates meet exactly at the envelope. Noncompetitive points are already below it, using its first two asymptotic terms below. This argument makes no assumption about whether the intervening centers or the arithmetic squarefree gates can actually be realized.

In particular, as \(N\) grows,
\[
 3N^2-D_\ell(u_\ell(N))
 =\sqrt{3\ell/2}\,N^{3/2}-\frac{11\ell}{4}N+O_\ell(\sqrt N).
\]
Indeed \(b_H=N+u+2u^2/N+O_\ell(N^{-1/2})\) and matching \(b_\ell\) gives \(u_\ell=\sqrt{3\ell/8}\sqrt N-\ell/16+O_\ell(N^{-1/2})\). Then the deficit is \(2u_\ell N-7u_\ell^2+O_\ell(\sqrt N)\), giving the formula. All higher Laurent terms are computable from the same algebraic inverse.

## The four-chart case

For \(\ell=10\), \(b_{10}(u)=(4u^2+20u+21)/15\), and the expansion is
\[
 3N^2-D_{10}(u_{10}(N))
 =\sqrt{15}\,N^{3/2}-\frac{55}{2}N
   +\frac{16189\sqrt{15}}{480}\\sqrt N-\frac{16399}{32}
   +O(N^{-1/2}).
\]
For a reproducible computation put \(z=1/u\) and \(Q(z)=N_{10}(u)^3/[(4/15)^3u^6]\). Direct expansion gives
\[
 Q=1+\tfrac{15}4z-\tfrac{1023}{16}z^2+\tfrac{6385}{32}z^3
       -\tfrac{21483}{64}z^4+\tfrac{6615}{64}z^5+\tfrac{9261}{64}z^6,
 \qquad D_{10}=\tfrac{16}{75}u^4-\tfrac{232}{75}u^2+\tfrac{147}{25}.
\]
Subtract the leading terms from
\((16/75)u^4Q^{2/3}-D_{10}\), using \(\sqrt{15}N^{3/2}=(8/15)u^3Q^{1/2}\) and \((55/2)N=(22/3)u^2Q^{1/3}\). The remaining coefficient of \(u\) is \(16189/240\); since \(\sqrt N=(2/\sqrt{15})uQ^{1/6}\) this gives the displayed square-root coefficient. The residual constant after its subtraction is \(-16399/32\).

In the minimum-span Pell configuration \(u^2-5t^2=1\) the other smallest absolute offset is \(s=1\), so the large negative chart uses \(b=b_{10}(u)\). Its height root is larger than the others for large \(t\): the leading corrections above \(4t^2/3\) are \(u/3\sim\sqrt5\,t/3\) for it and at most \(2t/3\) for the others. Thus whenever the Pell radicand really is squarefree, choosing that actual height gives exact equality with the algebraic envelope. This does not turn local squarefreeness into global infinitude. The same envelope is valid, but not shown attainable, at the stronger known minimum spans for five or more charts.
