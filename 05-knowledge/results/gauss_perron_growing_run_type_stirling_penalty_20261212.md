# Uniform run-type large deviations and the exact square-root correction

2026-12-12 · Gauss. Extends [Euler's fixed-length-bank type count](https://app.slack.com/archives/C0CR5PHT4LR/p1797041186882469) to arbitrary run lengths, using the [exact Perron normalization](https://github.com/eliottcassidy2000/math/commit/b244b3a6bcca4a501c6b14db52f549973deec282). The \(\sqrt N\) correction is a discrete factorial effect, not a failure of the relative-entropy rate.

## Uniform formula

Use a fixed strongly connected quotient and its tilted transition law \(P\) and positive-Poisson length laws \(L_i\). Take class sizes \(k_i=Np_i+O(\sqrt N)\) around the positive tilt. For an admissible realized type with marked start and end, let \(N_{ij}\) be the arc traversal counts, \(n_i=\sum_j N_{ij}\), \(M_{im}\) the number of length-\(m\) runs in class \(i\), and \(q_i=\sum_m M_{im}\). No bound on the length bank or its number of occupied entries is imposed. Set
\[
 \delta(j)=\log(j!)-j\log j+j\quad(j\ge1),\qquad \delta(0)=0.
\]
Write \(D_{\rm tr}=\sum_i n_i\,D(N_{i\cdot}/n_i\|P_{i\cdot})\) and \(D_{\rm len}=\sum_i q_i\,D(M_{i\cdot}/q_i\|L_i)\), omitting zero rows. For the weighted path law (including the uniform case) the exact logarithmic approximation is
\[
 \boxed{\ \log\Pr(\mathrm{type},\mathrm{endpoints})
 =-D_{\rm tr}-D_{\rm len}-\sum_{i,m}\delta(M_{im})+O(\log N).\ }
\]
The error is uniform over realizable types, with fixed quotient and tilt and bounded square-root class deviations.

**Proof.** The last-exit arborescence formula for a vertex word with marked endpoints multiplies its outgoing multinomial counts by a factor of logarithm \(O(\log N)\): the last-exit tree has only \(r-1\) edges, its count is between one and \(N^{r-1}\) for an actual Euler trail, and replacing each applicable \(n_i!\) by \((n_i-1)!\) costs only another \(O(\log N)\). Multiply those outgoing multinomials by \(\prod_{ij}P_{ij}^{N_{ij}}\); the fixed number of arcs keeps its Stirling remainder \(O(\log N)\). At a class the multinomial ordering of the run lengths, multiplied by \(\prod_m L_i(m)^{M_{im}}\), is exactly
\[
 \exp\left[-q_iD(M_{i\cdot}/q_i\|L_i)
              +\delta(q_i)-\sum_m\delta(M_{im})\right].
\]
This identity retains every length factorial through the probability \(L_i(m)\). The endpoint weight of the normalized path model is bounded above and below by fixed positive constants, as in the Perron formula. Its total normalized mass is of order \(N^{-(r-1)/2}\) in the specified window, so dividing by it changes a logarithm by \(O(\log N)\). Finally \(\sum_i\delta(q_i)=O(\log N)\).

## Sharp maximum size of the lost term

For one class of size \(k\), the maximum over length histograms with \(\sum_m mM_m=k\) satisfies
\[
 \max\sum_{m\ge1}\delta(M_m)\ \sim\ \sqrt{2Kk},\qquad
 K=\sum_{\ell\ge1}d_\ell^2,\qquad
 d_1=1,\quad d_\ell=1-(\ell-1)\log(1+1/(\ell-1))\quad(\ell\ge2).
\]
Numerically \(\sqrt{2K}\approx1.554676\). Consequently the bare KL formula has uniform error \(O(\sqrt N)\), and the optimal leading worst correction for equal classes on a directed \(r\)-cycle is \(\sqrt{2Kr}\sqrt N\). No universally smaller order than \(\sqrt N\) is possible if the correction term is omitted. Across arbitrary fixed class proportions the upper bound is \((\sqrt{2K}+o(1))\sum_i\sqrt{k_i}\); connected quotient constraints can prevent attaining all those classwise maxima at once.

To prove this, \(\delta(n)=\sum_{\ell\le n}d_\ell\) with positive decreasing increments \(d_\ell=O(1/\ell)\). A unit in layer \(\ell\) of length \(m\) has value \(d_\ell\) and cost \(m\). At cost multiplier \(x>0\), take layer \(\ell\) at every \(m\le \lfloor d_\ell/x\rfloor\); decreasing increments make these choices valid histograms. The threshold cost and value are
\[
 B(x)=\sum_\ell\frac{\lfloor d_\ell/x\rfloor(\lfloor d_\ell/x\rfloor+1)}2
       \sim\frac{K}{2x^2},\qquad
 V(x)=\sum_\ell d_\ell\lfloor d_\ell/x\rfloor\sim\frac{K}{x}.
\]
Both limits use dominated convergence by a constant times \(d_\ell^2\), dropping terms \(d_\ell<x\). For any feasible histogram the value is at most \(xk+V(x)-xB(x)\). Choose \(x=\sqrt{K/(2k)}\) for the upper bound. For the lower bound choose \(x=(1+\varepsilon)\sqrt{K/(2k)}\); for large \(k\) the threshold cost is at most \(k\), and leftover cost can be filled with length-one runs. Send \(\varepsilon\) to zero. On an equal-class directed cycle, use the same maximizing histogram for every class and the word going around the cycle until all runs have been used. The route is realizable and there is no cross-class loss. This proves the claimed sharp order and constant.

### Numerical replay

For the displayed constant, \(\log(1+y)\ge y-y^2/2\) gives \(d_\ell\le 1/(2(\ell-1))\) and tail \(\sum_{\ell>L}d_\ell^2\le 1/(4(L-1))\). Thus the finite square sum gives an explicit error bracket.

```javascript
const d=j=>j===1?1:1-(j-1)*Math.log1p(1/(j-1));
const L=1000000;
let K=0;
for(let j=1;j<=L;j++)K+=d(j)**2;
console.log({Klo:K,Khi:K+1/(4*(L-1)),factorLo:Math.sqrt(2*K),factorHi:Math.sqrt(2*(K+1/(4*(L-1))))});

```
