# A growing MRB Hankel shift moves the arcsine edge

Let $a_j=j^{1/j}-1$ and $H_{n,s}=(a_{i+j+s})_{0\le i,j<n}$, $s\ge2$. Use the [signed moment density](https://github.com/eliottcassidy2000/math/blob/a0cbf73c6e815442929a595977baeda3027478ff/research/riemann-mrb-hankel-inertia-arcsine-sign-law.md), written $a_j=\int_0^1x^{j-1}f(-\log x)\,dx$, with $f=\sum_{k\ge1} h^{*k}/k!$ and $h(t)=-\log t-\gamma$. The sign sets below are those of $f(-\log x)$.

**If $s/n\to\kappa\in[0,\infty)$, the limiting positive and negative inertia fractions are the masses of their sign sets under**
\[
 d\nu_\kappa(x)=\frac{\kappa+2}{2\pi}\,
   \frac{\sqrt{x-x_\kappa}}{x\sqrt{1-x}}\,
    1_{(x_\kappa,1)}(x)\,dx,\qquad
 x_\kappa=\left(\frac{\kappa}{\kappa+2}\right)^2 .
\]
The null fraction tends to zero. At $\kappa=0$ this is the arcsine law of the unshifted Hankel matrices (also valid for any sublinear shift). A linear shift moves the left edge and excludes part of the signed density; it is not a rigid phase clock.

## Move the positive measuring weight, without changing inertia

Use the orthonormal polynomials for $x^{s-2}(1-x)^{-1/2}\,dx$. This turns the Hankel form by congruence into compression of multiplication by the *fixed* symbol
\[
g(x)=x\sqrt{1-x}\,f(-\log x).
\]
It is continuous on $[0,1]$ when extended by zero at both endpoints. At $x=1$ this follows from $f(t)=O(1+|\log t|)$ near $t=0$ as in the arcsine proof. At $x=0$, for any $\epsilon>0$, the function $h_\epsilon(t)=e^{-\epsilon t}h(t)$ belongs to $L^1\cap L^2$. Then the weighted convolutions for $k\ge2$ satisfy $\|h_\epsilon^{*k}\|_\infty\le\|h_\epsilon\|_2^2\|h_\epsilon\|_1^{k-2}$. The exponential series gives $f(t)=O_\epsilon(e^{\epsilon t})$ for $t\ge1$; take $\epsilon<1$. The analytic zero set inside $(0,1)$ has measure zero by the cited proof.

The positive Jacobi basis has parameters $\alpha=-1/2,\ \beta=s-2$ on $[-1,1]$ after $z=2x-1$. Use the [Jacobi three-term recurrence and norm](https://dlmf.nist.gov/18.9.E2) (also [DLMF table 18.3.1](https://dlmf.nist.gov/18.3.T1)). For index $j$ with $j/n\to t>0$, the off-diagonal and diagonal recurrence coefficients for multiplication by $x$ tend respectively to
\[
 A(t)=\frac{t(t+\kappa)}{(2t+\kappa)^2},\qquad
 B(t)=\frac{1+\kappa^2/(2t+\kappa)^2}{2}.
\]
For example the diagonal on the $z$ interval is $(\beta^2-\alpha^2)/[(2j+\alpha+\beta)(2j+\alpha+\beta+2)]$, and one changes it by $b\mapsto(1+b)/2$. Off-diagonals on $x$ are one half their $z$ counterparts. These limits are uniform on compact subintervals of $0<t\le1$. Near $t=0$ the coefficients are still uniformly bounded since multiplication by $x$ has norm at most one.

## Average the local arcsine laws

For a polynomial symbol, compression is banded. The normalized trace of any fixed power tends to the average over $t\in[0,1]$ of the constant-coefficient trace, because away from $o(n)$ boundary indices, the finitely many nearby coefficients converge to $A(t),B(t)$. The constant-coefficient law is that of $B(t)+2A(t)\cos\theta$ with uniform $\theta\in[0,\pi]$. Therefore its upper edge is 1 and its lower edge is $\kappa^2/(2t+\kappa)^2$. Uniform approximation of $g$ on $[0,1]$ by polynomials transfers the resulting spectral limit to its compression: the operator-norm error is at most the uniform approximation error. The limit thus has eigenvalue law $g_\#\nu_\kappa$. No positive mass lies at zero since $\nu_\kappa$ is absolutely continuous and interior zeros of $g$ have measure zero. Approximate the sign indicators to conclude.

For $\kappa>0$, integrate the local density over $t$ from the first index where $x$ is in its interval to 1. Substituting $u=2t+\kappa$ yields
\[
\frac1{2\pi\sqrt{1-x}}\int_{\kappa/\sqrt{x}}^{\kappa+2}
        \frac{u\,du}{\sqrt{xu^2-\kappa^2}}
 = \frac{\sqrt{x(\kappa+2)^2-\kappa^2}}{2\pi x\sqrt{1-x}}.
\]
The $\kappa=0$ distribution follows directly from $A=1/4,\ B=1/2$.

In particular, let $x_*=\sup\{x:f(-\log x)<0\}$. The known positive neighborhood of 1 gives $x_*<1$, and a negative open interval gives $x_*>0$. For $\kappa<2\sqrt{x_*}/(1-\sqrt{x_*})$ there is a positive limiting fraction of negative directions; from that threshold on the negative fraction is zero. This asserts a bulk sign transition, not the disappearance of every negative eigenvalue for every finite $n$.

## Beyond the strict edge threshold the matrices are eventually positive definite

The zero negative *fraction* above can be strengthened to an exact finite-inertia conclusion whenever
\[
 \kappa>\kappa_*:=2\sqrt{x_*}/(1-\sqrt{x_*})
\]
and $s/n\to\kappa<\infty$. For $\kappa<\kappa_*$ the preceding negative bulk already forbids eventual positivity. The boundary $\kappa=\kappa_*$ is not settled here.

Choose $\delta>0$ small and $b$ strictly between $x_*$ and $x_{\kappa/(1+\delta)}$, avoiding zeros of $g$. Let $m=\lfloor\delta n\rfloor$ and compress multiplication by $x$ to the first $n+m$ Jacobi coordinates for the same positive weight $\rho_s(x)=x^{s-2}(1-x)^{-1/2}$. The smallest eigenvalue of this larger Jacobi compression is at least $x_{\kappa/(1+\delta)}-o(1)$. In fact the recurrence estimates used above are uniform also down to index 0 when the ratio of the parameter to dimension tends to a **positive** number. Gershgorin gives a minimum at least the minimum of $B(t)-2A(t)+o(1)$, and that lower edge is decreasing in $t$. The absent off-diagonal at the last row only improves the bound.

For any polynomial $p$ of degree $<n$ with $\|p\|^2_{\rho_s}=1$, the first $m$ iterates of compressed multiplication by $1-x$ act exactly as ordinary multiplication (degrees never exceed $n+m-1$). Consequently
\[
 \int_0^b |p(x)|^2\rho_s(x)\,dx
 \le \left(\frac{1-x_{\kappa/(1+\delta)}+o(1)}{1-b}\right)^{2m}
 \le e^{-cn}.
\]
This bounds the negative contribution to the Hankel form uniformly in $p$, since $g$ is bounded and all its negative points lie below $b$.

It remains to keep the positive part from becoming exponentially small at an isolated zero or at 1. On $[b,1)$, $g$ has finitely many zeros, each of finite order, and is positive near 1 with $g(x)\gg\sqrt{1-x}$. The latter follows directly from the leading $-\log t-\gamma$ in $f(t)$ as $t=-\log x\to0$. Consequently $g$ is bounded below by a fixed positive constant times $\sqrt{1-x}$ and the product of the corresponding powers of the distances to its finitely many interior zeros.

Here is a uniform polynomial bound on localization near any of these exceptional points. For each $x\in[b,1]$ take an interval of length $1/n$ containing $x$ within $[b/2,1]$. On that interval, $y^{s-2}$ is comparable to $x^{s-2}$ uniformly since $s=O(n)$, and $(1-y)^{-1/2}\ge1$. The elementary polynomial evaluation bound on an interval $I$,
\[
|p(x)|^2\le (n^2/|I|)\int_I|p(y)|^2\,dy,
\]
follows by scaling the Legendre basis and summing the squares of its first $n$ values, each ordinary Legendre polynomial bounded by one. It follows that $|p(x)|^2 x^{s-2}\ll n^3$ for all $x\in[b,1]$. An interval of length $n^{-8}$ thus carries $O(n^{-1})$ of the normalized mass even at 1, where the remaining weight integrates as a square root. Remove such neighborhoods of every zero and of 1. Outside them and above $b$, at least half the mass remains for all large $n$, and $g$ is bounded below by a fixed power of $n^{-1}$. This polynomial positive contribution dominates the exponentially small negative contribution. The shifted form is therefore positive definite for all sufficiently large $n$.
