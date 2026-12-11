# The width and shape of a rare finite-edit class peak

For a Haar 2-adic input let $J_h$ count its finite raw edits whose parity edits have length at most $h$, including zero. The same assertions hold for the upward and downward counts, each including zero. Set $c=\log_2 3$, $\gamma=1-c/2$, $\sigma=c/2$, and
$$
             Z_h=\frac{\log_2 J_h-\gamma h}{\sigma\sqrt h}.
$$
The one-width Gaussian and ordinary class-size invariance principle come from coupling to the odd-step count. Here the sampling conditions on a rare, growing peak in the **actual class size**. [Class-size theorem](EDIT-CLASS-SIZE.md) · [MRB Haar peak at its own extreme scale](../mrb_haar_extreme_excursion_brownian_drift_20261211.md)

**PROVED.** For $u=u_h\to\infty$ with $u=o(h^{1/6})$,
$$
              \Pr(Z_h\ge u)\sim\overline\Phi(u)
                      \sim e^{-u^2/2}/(u\sqrt{2\pi}).
$$
Given $Z_h\ge u$, put $m=h/u^2$. On every compact interval of $t\in\mathbb R$, with interpolation between successive widths,
$$
 u\{Z_{h+\lfloor mt\rfloor}-u\}\quad\Longrightarrow\quad
          E+B(t)-|t|/2 .
$$
Here $E$ is exponential of mean one, independent of the two independent halves of standard two-sided Brownian motion $B$. The same law holds at lower peaks upon replacing $Z$ by $-Z$. For every $u\to\infty$, $u=o(\sqrt h)$, the wider logarithmic regime satisfies $\log\Pr(\pm Z_h\ge u)\sim-u^2/2$.

In particular the conditional probability of another exceedance at the indicated width displacement tends to $2\overline\Phi(\sqrt{|t|}/2)$. For each fixed $A$, the number of above-threshold widths with $|j-h|\le Am$, divided by $m$, converges in conditional law to the occupation time of the limiting path above zero on $[-A,A]$. Its conditional expectation converges as well. Sending $A\to\infty$ **after** the width limit gives expected scaled occupation 8, by integrating the two-sided exceedance formula. This includes returns above threshold after a downcrossing.

**PROVED.** From the selected peak let $D_+$ and $D_-$ be the numbers of widths to the first strict downcrossing, looking forward and backward respectively. Truncate the backward search at its available left boundary if necessary. Their joint conditional limit, divided by $m$, has Laplace transform
$$
    \lim_{h\to\infty}\mathbb E[e^{-sD_+/m-tD_-/m}\mid Z_h\ge u]
       =\frac{1}{\sqrt{1/4+2s}+\sqrt{1/4+2t}},\qquad s,t\ge0 .
$$
The two directions share the peak's overshoot. Their Brownian innovations are independent. This gives a discrete crossing observable at a moving nonlinear class-size threshold.

## Exponential control of the class error

Put $S_j=j-2g_j$, where $g_j$ is the number of odd steps. This is an ordinary symmetric simple walk under the parity code. Uniformly on windows $h/2\le j\le2h$, for $v\ge4$,
$$
 \Pr\!\left(\max_j |\log_2 J_j-\gamma j-\sigma S_j|>C v\right)
        \le C h^2 e^{-c_1v}+C h e^{-c_1 h}.
$$
Indeed put $R_g=2^j/3^g$. There are at most $3^g$ classes at weight $g$, so the probability of a class smaller than $2^{-v}R_g$ is at most $(j+1)2^{-v}$. A word with $Y_j=B_w/2^j\le2^{v/2}$ lies in an interval of raw addresses of length at most $2^{v/2}R_g$ for its class. The uniform half-moment of $Y_j$ in the class-size theorem makes the probability of failing this cutoff $O(2^{-v/4})$. The chance that the sampled class has fewer than half good members is at most twice that. With a good majority and $R_g\ge1$, the class has size at most $2(1+2^{v/2}R_g)$. The exceptional event $R_g<1$ has exponentially small probability in $j$ by a binomial tail. For either directional count, conditional uniform rank loses an additional factor $2^v$ with probability at most $2^{-v}$. Sum over the width window. [Endpoint, rank and moment estimates](EDIT-CLASS-SIZE.md)

Choose $v=A(u^2+\log(h+2))$ with a sufficiently large absolute $A$. Failure of the error bound is $o(\overline\Phi(u))$, while the error multiplied by $u/\sqrt h$ tends to zero when $u=o(h^{1/6})$. To transfer rare conditioning itself, the symmetric difference of the peak events for $Z_h$ and $S_h/\sqrt h$ is contained in this failure event and the walk's band of width $O(v)$ around $u\sqrt h$. That band has probability $o(\overline\Phi(u))$ by the binomial overshoot asymptotics below. Thus either peak may be used for conditioning, even for tests of the whole window. The transformed paths differ by $o_{\Pr}(1)$ uniformly there under the conditional laws.

For the wider logarithmic statement choose $u^2+\log(h+2)\ll v\ll u\sqrt h$. The exponential error is negligible on the probability scale $e^{-u^2/2+o(u^2)}$. Stirling's formula for the binomial yields $\log\Pr(S_h\ge w\sqrt h)\sim-w^2/2$ for $w\to\infty$, $w=o(\sqrt h)$. For example the local mass at the first supported point is $\asymp h^{-1/2}\exp[-hI(w/\sqrt h)]$, where $I(x)=((1+x)\log(1+x)+(1-x)\log(1-x))/2=x^2/2+O(x^4)$. Summing the successive binomial ratios yields a factor comparable to $\sqrt h/w$: the ratios decrease, and stay $1-O(w/\sqrt h)$ through a fixed multiple of $\sqrt h/w$ points. The two perturbed thresholds $w=u+O(v/\sqrt h)$ have the same logarithmic rate.

## The moving walk threshold supplies the two drifts

In the smaller stated regime, Stirling at $s=u\sqrt h+x\sqrt h/u+O(1)$ on the correct parity lattice gives
$$
 \Pr(S_h\ge u\sqrt h+x\sqrt h/u)\sim \overline\Phi(u)e^{-x}
$$
for each fixed real $x$. Indeed the local central-binomial prefactor is $\sqrt{2/(\pi h)}$, $hI(s/h)=u^2/2+x+o(1)$ and the ratio across one two-step lattice spacing is $(h-s)/(h+s+2)$. The successive ratios on the overshoot scale give the integral of $e^{-x}$, with a geometric upper tail from their monotone decrease. This both proves the exponential excess and justifies the vanishing-width band used above.

Condition on $S_h=s$ in a bounded overshoot range. The last $q=\lceil Am\rceil$ increments read backward form a sample without replacement from the signs making up $s$. Uniformly in these $s$, their law is within $o(1)$ in TV of independent signs with mean $s/h$. To see this, in that independent tilted model their likelihood ratio under conditioning on the total is $\Pr_p(S_{h-q}=s-y)/\Pr_p(S_h=s)$ at a sampled sum $y$. The denominator is a central binomial mass for $p=(1+s/h)/2$. The ratio tends uniformly to one for $|y-qs/h|\le M\sqrt q$ by Stirling and $q=o(h)$; it is bounded uniformly over all $y$ by the maximal binomial mass estimate. Send $M\to\infty$ using the variance bound. Future signs are fresh unbiased signs independently of the backward sample. Their centered processes on the $m$-step scale converge to independent standard Brownian motions, uniformly in the bounded overshoot range, by the bounded-increment invariance principle (the tilted variances tend to one). Equivalently one can couple the tilted signs to fair ones by common uniforms; the centered partial-sum difference divided by $\sqrt m$ tends to zero by the maximal variance inequality since $|p-1/2|\to0$.

In units $\sqrt m$, a forward walk increment has zero mean while a reversed increment over $m|t|$ steps has mean $-|t|+o(1)$. Normalization at $\sqrt{h+\lfloor mt\rfloor}$ adds $-t/2+o(1)$ in either direction after scaling, since the current height has size $u\sqrt h$. The two effects give $-|t|/2$. Uniform conditional convergence of the centered increments over bounded overshoots makes the Brownian pieces independent of the exponential excess. Reflection gives lower peaks as well.

Finally $\Pr(E+B(t)-|t|/2\ge0)=2\overline\Phi(\sqrt{|t|}/2)$ by integrating the exponential tail against its Gaussian increment. The zero set has Lebesgue measure zero almost surely, which allows passage to occupation times. For first downcrossings the limiting path starts strictly above zero, hits in finite time on each side, and crosses strictly below immediately after hitting. These continuity properties give both stopping-time limits from compact path convergence, by letting the compact interval increase. From starting height $z>0$ the transform for Brownian motion of drift $-1/2$ to hit zero is $\exp[-z(\sqrt{1/4+2s}-1/2)]$, by its exponential martingale. Multiply the two transforms conditionally on $E=z$, then integrate in $z$, obtaining the displayed formula.

## Which endpoints can be observed at a rare peak?

**PROVED.** In the peak regime above, let $a=x\bmod 2^h$ be canonical. Record the first $r$ binary digits of $a/2^h$ and the low $t$ bits of $T^h(a)$. If
$$
                   (r+2^t)u e^{u^2/2}=o(\sqrt h),
$$
the conditional peak law and these marks approach the product of the same limiting peak and independent uniform mark cells. More precisely the difference against a product of any bounded-Lipschitz compact-window path test and any mark test bounded by one tends to zero, uniformly over the latter. The real coordinate $T^h(a)/3^{g_h}$ can replace $a/2^h$. In particular for every fixed $\delta>0$, if $u^2\le(1-\delta)\log h$, the limiting peak, overshoot and both first crossing times are jointly independent of the uniform real endpoint and Haar dyadic endpoint.

Indeed apply the marked section bound with burn-in $\lfloor h/2\rfloor$. It retains the count at that time and every subsequent parity through $h$, which determine the walk values throughout every fixed backward peak window. Its joint TV error is $O((r+2^t)/\sqrt h)$. The future fair parities are independent of the whole low raw prefix, since the remaining raw tail is Haar and the section slope is odd. Dividing the joint comparison error by the rare walk peak probability makes it $o(1)$ under the displayed condition. The class-error replacement is also $o(1)$ under this conditioning, by the preceding proof. The probability of changing a leading real cell upon replacing $a/2^h$ by its real normalized endpoint is exponentially small here by the section bin-replacement bound, and remains negligible after peak conditioning. Apply the crossing-time continuity argument to the resulting product limit. [Marked real and dyadic section theorem](SECTION-LIMIT.md)
