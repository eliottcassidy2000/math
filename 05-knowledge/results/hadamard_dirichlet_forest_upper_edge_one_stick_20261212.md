# One angular atom carries almost all mass at the top of the forest mark

Let H=c M_k in the [bounded forest-clock factorization](https://github.com/eliottcassidy2000/math/commit/64e36fe337c252483f1cccfced9d7444eac4d147), so H is a Dirichlet mean with concentration k>0 and base value
\[
Y=\frac{\sin V}{V}\exp(V\cot V),\qquad V\sim\mathrm{Unif}(0,\pi).
\]
It lies below e. Under the [size-biased Dirichlet stick representation](https://www3.stat.sinica.edu.tw/statistica/j4n2/j4n216/j4n216.htm), write
\[
 e-H=(1-W)D+WR,\qquad
 D=e-Y,\quad R=e-H',\quad W\sim\mathrm{Beta}(k,1),
\]
where D,R,W are independent and H' is a fresh copy of H. The size of the first atom is 1-W.

**Conditional mechanism.** Given e-H<=epsilon for epsilon tending to zero, the first atom takes mass 1-O_P(epsilon). More precisely
\[
 (D/\epsilon,\; WR/\epsilon,\;1-(D+WR)/\epsilon)
 \ \Longrightarrow\ \mathrm{Dirichlet}(1/2,k,1).
\]
Independently in the limit, the residual deficit R has its original law tilted by R^(-k), with no normalizing factor needed. In particular W/epsilon tends to the second Dirichlet coordinate divided by this tilted R. Thus the extra half-power at the edge comes from a sharp angular mark, while the k-power measures the residual mass split off from that mark.

## Two normalizations from the Lambert transform

The base angle gives log Y=1-V^2/2+O(V^4) near its unique maximum at zero, so Pr(D<=d)~A sqrt(d), where A=sqrt(2/e)/pi. Its local density is asymptotic to A/(2 sqrt(d)). At the critical negative Lambert argument, the exact Dirichlet mean transform gives
\[
 \mathbb E R^{-k}
 =e^{-k}\lim_{q\downarrow-1/e}\exp[-kW_0(q)]=1,
\]
by monotone convergence. The transform identity for q>-1/e follows either from the gamma law or analytic continuation of the bounded mean.

The total endpoint mass is
\[
 \Pr(e-H\le\epsilon)
 \sim \frac{\Gamma(k+1)}{\sqrt{2\pi e}\,\Gamma(k+3/2)}
               \epsilon^{k+1/2}.
\]
For completeness apply Stirling to the exact moments
E[(H/e)^n]=Gamma(k+1)(k+n)^(n-1)/(Gamma(k+n)*e^n). This is asymptotic to Gamma(k+1)e^k n^(-k-1/2)/sqrt(2 pi). The [Laplace–Stieltjes Tauberian theorem](https://www.cambridge.org/core/books/abs/regular-variation/karamata-theory/3AE606B1554DD31F5211C1FFE0F0B3C7) applied to -log(H/e), using monotonicity between integer and real transform parameters, gives the displayed constant.

## The event with one dominant stick already supplies the entire asymptotic

Restrict first to W<=1/2. Conditional on R, the change of variables U=D/epsilon, V_*=WR/epsilon gives the second density k epsilon^k R^(-k) V_*^(k-1), valid up to V_*<=R/(2epsilon). On the event of interest U<=2 and V_*<=1. The first scaled density is bounded by a fixed multiple of sqrt(epsilon) U^(-1/2) there and has its stated asymptotic. Since E R^(-k)=1, dominated convergence applies to bounded test functions of U,V_*,R. The region (1-W)U+V_*<=1 converges to the simplex U+V_*<=1 and the resulting product density is proportional to U^(-1/2) V_*^(k-1) R^(-k). Integrating the simplex gives
\[
 A\,\frac{\Gamma(k+1)\Gamma(3/2)}
             {\Gamma(k+3/2)}\,\epsilon^{k+1/2}.
\]
This is exactly the full endpoint constant above. Thus W>1/2 is negligible under the conditioning; the stick decomposition supplies the claimed conditional joint law and confirms that no competing multi-stick mechanism has the same edge probability.

This theorem is about the bounded mark of the limiting fast clock. The law of the leftover coordinate is a literal simplex law, separate from the combinatorial rooted forests counted by its moments.
