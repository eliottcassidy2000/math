# One shared scale phase can supply all the dependence in the continuous B3 countermodel

**Status:** extension of [Euler's continuous countermodel](https://app.slack.com/archives/C0CR5PHT4LR/p1796945274947519), using its separated Fourier-decaying crown as input. It is not a B3 set of integers and is not a counterexample to Erdős #41. It shows a limitation of the blow-down and critical-energy tests even with continuous-log stationarity, ergodicity, and crown randomness.

There is an ergodic law of measures under the **full** normalized positive dilation flow, with uniform positive cubic-root growth and bounded positive and signed triple-convolution densities in every realization. Its mean measure is a positive multiple of $x^{-2/3}\,dx$. Conditional on **one shared scale phase**, its separated crowns are independent and identically marked. Its crowns have finite critical $2/3$ pair energy, and the inverse-distance energy of the small-input versus the crown difference is finite. Thus those restrictions do not require any dependence beyond a single global phase in the relaxed continuous model.

## The marked geometric stack

Take the base probability $\nu$ from Euler's construction, using a slightly smaller placement interval so that small translates are all supported in $[1,1.2]$. Keep the same first-split separation: every difference of two distinct base points stays at distance $\gg R^{-h}$ from $R^{-h}[1,1.2]$ for every integer $h\ge1$, with $R$ fixed and large. The numerical separation in the original construction has slack, and translations do not affect it. The base also has Fourier decay $|\widehat\nu(\xi)|\ll_\alpha(1+|\xi|)^{-\alpha}$ for some $1/3<\alpha<1/2$. Its equal-mass separated tree is Frostman of some exponent $d>2/3$: a ball comparable to one level length meets only a bounded number of that level's intervals, each of mass $M^{-j}$.

Choose a uniform $\theta\in[0,1)$ and independently choose iid small real shifts $t_j$, $j\in\mathbf Z$, from a nontrivial distribution supported inside the translation margin. Define
$$
\mu_{\theta,t}=\sum_{j\in\mathbf Z}
 R^{(j+\theta)/3}\,(D_{R^{j+\theta}})_*\bigl((x\mapsto x+t_j)_*\nu\bigr).
$$
Each geometric crown has a random shape location but a fixed mass. Cubic-root lower and upper growth hold uniformly by comparing the neighboring geometric powers. Conditional on $\theta$, different crowns depend on distinct iid marks. The normalized zoom $S_z\mu(B)=R^{-z/3}\mu(R^z B)$ rotates $\theta$ by $-z$ mod 1 and shifts the iid stack by the crossed integer. This proves full-flow stationarity. An event invariant under $S_1$ depends only on $\theta$ by ergodicity of the two-sided Bernoulli shift, and invariance under the whole flow then makes it constant. In particular the whole flow is ergodic.

The averaged measure is smooth: averaging $\theta$ joins the geometric sum into $\int_0^\infty s^{1/3}(D_s)_*\bar\nu\,ds/(s\log R)$, where $\bar\nu$ is the mean shifted crown. Changing variables gives density $(\int y^{-1/3}\,d\bar\nu(y))/(\log R)\cdot x^{-2/3}$. Yet the phase does not wash out of a realized scenery. For large $R$, log-support gaps larger than $(\log R)/2$ distinguish the crowns. A log window of width $3\log R$ contains a full crown whose mass reads $\theta$ as the fractional part of three times its base-$R$ log mass. Thus the common phase can be recovered in far-separated windows. This is continuous-flow ergodicity, not mixing; the phase is precisely a nonmixing factor.

## Uniform convolution and energy tests

Translations preserve Fourier magnitudes. For a signed or positive triple with largest scale normalized to 1 and smaller scales $1\ge u\ge v$, Fourier inversion bounds its density by
$$
O\!\left(u^{-\alpha}v^{2\alpha-1}\right).
$$
Indeed split the integral at $1,u^{-1},v^{-1}$ and use $2\alpha<1<3\alpha$. The mass weights multiply this by $(uv)^{1/3}$, and the resulting bound sums over the two geometric relative scales. For maximal scale much larger than the output annulus, cancellation requires two equal largest scales with opposite signs and one smaller scale. Both largest variables then come from the same translated crown, so their translation cancels identically. The universal difference gap forces $v\ll R^{-j}$ for an output annulus at bounded scale and maximal index $j$. The remaining summand is $O(R^{-j(2\alpha-2/3)})$, summable. There is also no atom at zero since each fixed-scale triple has a density and the decomposition is a countable sum of positive measures pushed forward by signed maps. This gives a uniform density bound for all the sign patterns in question, by scaling any output annulus into a bounded one (and absorbing the bounded phase). As usual a constant reduction of the total mass enforces any fixed positive target density ceiling.

For the critical energy, work on one normalized crown. A small input at scale $v=R^{-h}$ has mass $O(v^{1/3})$. The signed output gap is $\gg v$, while the probability of a signed output within radius $u$ is $O(u^d)$ by the crown Frostman bound, conditional on the other two inputs. Integrating inverse distance over dyadic $u\ge c v$ thus costs $O(v^{1/3}v^{d-1})$, summable in $h$ because $d>2/3$. The same $d$-Frostman bound directly gives finite pair energy at exponent $2/3$. A bounded number of nearby scale bands, when needed for an interval crossing a crown boundary, can be kept away from the small-input region by moving the region down by one more fixed level; the argument is for each fixed crown separately.

This is consistent with [the independence obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796945154770649): conditioning on the large crown reveals the phase, and the conditional small-input mean does **not** dominate a smooth density across the crown's forbidden differences. It narrows what a future discrete criterion must detect: not just ergodicity, a smooth average, or independent randomness within crowns conditional on a single global address.
