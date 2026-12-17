# When a weak shared offset first requires a blank read

This extends [Euler's exact positive-site saturation and blank formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/82d135fb61fbe272d7353867eec3a377b4521154/research/artin-exact-saturation-with-common-mode-and-blank.md). Keep unit independent variance per read and let the *shared* variance be $\lambda=\theta/B$, where $B$ is the integer read budget and $\theta\ge0$ is fixed. The signal is $x^\alpha(1,x)$ on $[0,1]$, $\alpha>0$; estimate its second coefficient. Use the two positive sites $x,1$ given by Euler's support theorem and allow blank reads at 0. This is a scalar-design result, not a noise assertion about the original Artin arithmetic.

## Threshold and optimal sites

Put
$$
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

For fixed $\theta<\theta_*$, every sufficiently large exact integer optimum has *no* blank: outside a neighborhood of the unique optimum site there is a fixed scaled loss gap; inside, the derivative of the fixed-site scaled loss in $q_0$ at zero is uniformly positive. Convexity in $q_0$ then charges any physical blank at least a constant over $B$ in scaled loss, more than the $O(B^{-2})$ available by rounding on the blank-free face. For fixed $\theta>\theta_*$, every sufficiently large optimum has blanks, since the no-blank face has a strictly larger scaled loss. This does not decide the exact integer quotas in a shrinking window around the threshold.

Independent numerical sanity check: 60,396 direct grid comparisons across seven exponents and twelve values of $\theta$, plus continuous one-dimensional searches, matched the phase formulas. The proof above does not rely on this calculation.
