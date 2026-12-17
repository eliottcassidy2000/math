# When a weak shared offset first requires a blank read

This extends [Euler's exact positive-site saturation and blank formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/82d135fb61fbe272d7353867eec3a377b4521154/research/artin-exact-saturation-with-common-mode-and-blank.md). Keep unit independent variance per read and let the *shared* variance be $\lambda=\theta/B$, where $B$ is the integer read budget and $\theta\ge0$ is fixed. The signal is $x^\alpha(1,x)$ on $[0,1]$, $\alpha>0$; estimate its second coefficient. Use the two positive sites $x,1$ given by Euler's support theorem and allow blank reads at 0. This is a scalar-design result, not a noise assertion about the original Artin arithmetic.

## Threshold and optimal sites

Put
$
a=\frac{x^{-\alpha}}{1-x},\quad b=\frac1{1-x},\quad c=a-b,\quad A=a+b,\qquad
x_0=\frac{\alpha}{1+\alpha},\quad r_0=x_0^\alpha,\quad
\theta_*=\frac{1+r_0}{1-r_0}.
$$
Then $\theta_*$ is the sharp onset of a positive blank fraction. Below it the unique relaxed optimum has no blanks and the interior site is the unique minimizer of $A(x)^2+\theta c(x)^2$. At equality the site is $x_0$, still with zero blank fraction. Above it the site stays fixed at $x_0$; the exact relaxed blank fraction is
$$
q_0=\frac{1-r_0}{2}-\frac{1+r_0}{2\theta},
$$
and the minimum of $B$ times the variance is
$$
4a(x_0)^2\,\frac{\theta}{1+\theta}.
$$
The other optimal fractions in the active branch are $q_1=(1+1/\theta)/2$ at $x_0$, $q_2=r_0(1+1/\theta)/2$ at 1. Below threshold $q_1=a/A,\ q_2=b/A$.

For $\alpha=1$ the transition is exactly $\theta_*=3$: once active, $x_0=1/2,\ q_0=(\theta-3)/(4\theta)$, and the scaled variance is $64\theta/(1+\theta)$. For $\alpha=1/2$ the transition is $2+\sqrt3$ and $x_0=1/3$. The exponent convention matters even without a shared mode: $\alpha=1$ gives the independent leading constant $17+12\sqrt2$, while $\alpha=1/2$ gives 16. Both follow by minimizing $A(x)^2$; for the latter, $A=1/[\sqrt{x}(1-\sqrt{x})]$.

## Proof

For integer quotas set $q_i=k_i/B$, $q_0=z/B$. Euler's exact variance formula gives
$$
B V=\frac{a^2}{q_1}+\frac{b^2}{q_2}+\frac{c^2}{q_0+1/\theta},
\quad q_0+q_1+q_2=1 .
$$
Interpret the last term as zero at $\theta=0$. Relax the quotas to reals. For fixed $x,q_0$, Cauchy–Schwarz puts $q_1,q_2$ in ratio $a:b$, leaving $A^2/(1-q_0)+c^2/(q_0+1/\theta)$. This strictly convex function selects $q_0=0$ precisely when $\theta\le A/c=(1+x^\alpha)/(1-x^\alpha)$; otherwise the effective fractions in all three slots are proportional to $(c,a,b)$, with total $1+1/\theta$. Since $A+c=2a$, the optimized active loss is $4a^2/(1+1/\theta)$, uniquely minimized over all $x$ at $x_0$ by differentiating $\log a$.

For $\theta\le1$ the active region is empty. For $1<\theta<\theta_*$ it is $x<x_\theta$ with $x_\theta=((\theta-1)/(\theta+1))^{1/\alpha}<x_0$. The active loss strictly decreases to that seam, since $a'<0$ below $x_0$. Its derivative agrees there with the derivative of the inactive loss: differentiating the fixed-$q_0$ expression at $q_0=0$ gives the same derivative as the interior envelope when the optimal $q_0$ reaches 0. Consequently the inactive loss is still strictly decreasing at the seam. It has a unique minimum: $a$ is strictly log-convex, $b$ strictly convex, and $c=\alpha\int_0^1[x+t(1-x)]^{-\alpha-1}\,dt$ is positive and convex. Hence $A^2+\theta c^2$ is strictly convex and diverges at both endpoints. At $\theta=\theta_*$ the unrestricted Cauchy–Schwarz minimum is attained at $x_0$ on the seam, and for $\theta>\theta_*$ it is attained there with positive blank fraction. Strictness gives uniqueness in each case.

## What survives the integer read budget

For fixed $\theta$, round the relaxed fractions on the same active face with total $B$ and keep the optimal site. Fractions move by $O(B^{-1})$. The linear rounding term vanishes along that face because its active gradients agree and perturbations sum to zero; below or at threshold keep $q_0=0$. Thus the exact integer optimum is the displayed relaxed variance divided by $B$, plus a nonnegative $O_{\theta,\alpha}(B^{-3})$ correction. Exact finite-budget equality still requires the continuous quotas to be integers.

For fixed $\theta<\theta_*$, every sufficiently large exact integer optimum has *no* blank: outside a neighborhood of the unique optimum site there is a fixed scaled loss gap; inside, the derivative of the fixed-site scaled loss in $q_0$ at zero is uniformly positive. Convexity in $q_0$ then charges any physical blank at least a constant over $B$ in scaled loss, more than the $O(B^{-2})$ available by rounding on the blank-free face. For fixed $\theta>\theta_*$, every sufficiently large optimum has blanks, since the no-blank face has a strictly larger scaled loss. The next section gives the leading integer comparison in the shrinking window.

Independent numerical sanity check: 60,396 direct grid comparisons across seven exponents and twelve values of $\theta$, plus continuous one-dimensional searches, matched the phase formulas. The proof above does not rely on this calculation.

## The discrete window can have no residue modulus

The concurrent $\alpha=1$ analyses of [Riemann](https://github.com/eliottcassidy2000/math/blob/317a88a6ad59b49b9d5933579e7fec636ac0120d/research/artin-common-mode-first-blank-residue-threshold.md) and [Ramanujan](https://github.com/eliottcassidy2000/absolute-shtuka/blob/48cf118c1cec636cf712e1cc2c52aca91365913a/research/ramanujan-artin-common-mode-critical-blank-transition.md) give a three-residue clock. Here the weight exponent is allowed to vary. At $\alpha=1/2$, the analogous clock is an **irrational rotation**: at the single fixed setting $\lambda=(2+\sqrt3)/B+8/B^2$, both zero blanks and exactly one blank occur infinitely often among optimal designs in **each** residue class of **every** positive integer modulus.

To derive the quadratic compare against the unrestricted effective-budget lower bound at the current $\theta=\theta_*+\kappa/B$. Write $H=1+1/\theta$, $w=(a,b,c)$, $W=a+b+c=2a$, and $p=(k_1/B,k_2/B,z/B+1/\theta)$. The normalized loss decomposes exactly as
$$
BV-\frac{W(x_0)^2}{H}=
\frac{W(x)^2-W(x_0)^2}{H}+\sum_i\frac{(w_i(x)-W(x)p_i/H)^2}{p_i}.
$$
The reference fractions are $p_i^*=H w_i(x_0)/W(x_0)$. Rounding $k_1,k_2$ near their threshold quotas at $z=0$ gives loss gap $O(B^{-2})$ in this normalization. Because the two terms above are nonnegative and $W$ has a unique nondegenerate minimum tending to infinity at the endpoints, any minimizing site has $x=x_0+O(1/B)$. The squares with $p_i\le H$ then force $p-p^*=O(1/B)$ as well.

Let $H_*=1+1/\theta_*$, $p_i^0=H_*w_i(x_0)/W(x_0)$, $W_0=W(x_0)$, $y=B(x-x_0)$, and write the two independent residuals as
$$
u=k_1-\frac{B}{1+r_0}+\frac{\kappa}{2\theta_*^2},\qquad
v=z-\frac{\kappa(1+r_0)}{2\theta_*^2},\quad R=(u,-u-v,v).
$$
Then $B(p-p^*)=R+O(B^{-1})$. Taylor expansion of the exact identity gives the coefficient of $B^{-3}$ in the unscaled variance as the minimum over the two-coordinate quota lattice and $y\in\mathbf R$ of
$$
Q(y,R)=\frac{W_0 W''(x_0)}{H_*}y^2+\sum_i\frac{(w_i'(x_0)y-W_0R_i/H_*)^2}{p_i^0}.
$$
The error is $O(B^{-4})$, uniformly for bounded $\kappa$, by localization and smoothness around $x_0$; the positive definite quadratic also bounds its own minimizing shifts. This yields both bounds by using the true optimizing design for the lower bound and an integer minimizer of the displayed quadratic with its optimal $y$ for the upper bound. The only phase input is $\phi=\{B/(1+r_0)\}$.

For $\alpha=1/2$, minimizing in $y$ and dividing by a positive scalar gives $(u+\beta v)^2+\gamma v^2$ with
$$
\beta=(9-3\sqrt3)/7,\qquad \gamma=(-45+54\sqrt3)/49.
$$
These follow by completing the square using $x_0=1/3,\ w=(3\sqrt3/2,3/2,3(\sqrt3-1)/2),\ w'=(0,9/4,-9/4)$. For each integer $z\ge0$, the first term is the squared distance of $-\phi+\kappa/(2\theta_*^2)+\beta v$ to the integers. At $\kappa=8$ the following rational brackets suffice (all are strict, certified by $1.732050807<\sqrt3<1.732050808$):
$$
\begin{array}{c|cc}
 &z=0&z=1\\
\phi=0&(0.204,0.206)&(0.468,0.470)\\
\phi=1/2&(0.413,0.415)&(0.302,0.305)
\end{array}
$$
For all $z\ge2$, the $\gamma v^2$ term alone exceeds $2.36$. By continuity, the strict winners persist on open phase arcs, and the $O(B^{-4})$ error cannot reverse them on smaller closed arcs. Here $1/(1+r_0)=(3-\sqrt3)/2$ is irrational, so even restricting $B$ to a fixed arithmetic progression leaves these phases dense mod 1. Thus no finite modulus governs this first-blank decision.

At $\alpha=1$ the same quadratic instead uses phase $\{2B/3\}$; a numerical check recovered the independently proved critical values $7,5,6$. No grid or source-theorem hypothesis has been changed by this calibration model.

## Exact budget density at the square-root exponent

At the fixed setting above, the relative natural density of one-blank optima in every fixed arithmetic progression is
$$
\frac{1475-835\sqrt3}{92}=0.312364953\ldots.
$$
The remaining budgets have zero blanks, apart from a density-zero set where the leading comparison may tie or may be too close to decide.

Indeed, put $h=4(1+r_0)/\theta_*^2=12-20\sqrt3/3$, $\delta=\gamma(1-2h)>0$, and re-center the phase coordinate to $t=\phi-4/\theta_*^2+\beta h$ mod $1$, represented in $[-1/2,1/2]$. Compared with no blank, one blank raises the phase-independent cost by $\delta$ and moves the best lattice center from 0 to $\beta$ on the circle. Thus it wins precisely where $t^2-\operatorname{dist}(t-\beta,\mathbf Z)^2>\delta$ at leading order. The nearest center is $\beta-1$ on the left of $\beta-1/2$, and $\beta$ on the right. Subtracting the squared distances gives the two strict intervals
$$
 t<-\frac{1-\beta}{2}-\frac{\delta}{2(1-\beta)},\qquad
 t>\frac{\beta}{2}+\frac{\delta}{2\beta}.
$$
The first boundary lies between $-0.331$ and $-0.330$, the second between $0.357$ and $0.358$; the earlier $z\ge2$ lower bound is uniform in phase, and the $z=0$ cost is always $\le 1/4+0.204$. Their total length simplifies to $1/2-\delta/[2\beta(1-\beta)]$, the claimed number. Irrational rotation is uniformly distributed along every arithmetic progression (each nonconstant Fourier mode is a bounded geometric sum); exclude arbitrarily small neighborhoods of the two boundaries to make the asymptotic sign uniform. This same phase-counting idea appears in the concurrent [exact grid site-count density](https://github.com/eliottcassidy2000/math/blob/5827674705e7e5778e79109b9166c1c6d4edc958/research/ramanujan-artin-resonance-grid-exact-three-site-density.md). Its phase measures frequency locations; here it measures replication quotas on continuous sites. The densities are unrelated.
