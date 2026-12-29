# Recovering a plane from a sphere by sampling one irrational rotation

**PROVED.** Take the [three-dimensional Gauss sphere count](https://arxiv.org/abs/2610.29636) as the third problem. Its marked version retains an integer height on each point. Two choices of height give the square and triangular sections in the tournament formulas. The following quadrature works on the actual rotation from [Cassidy's constant](ANGLE.md), with no change to rational nodes.

## A positive quadrature and its contraction

Set $\alpha=1/(80C)$ and $W(k)=\exp(2\pi i k\alpha)$. For an integer $M\ge1$, take any continued-fraction convergent $p/q$ of $\alpha$ with $q\ge80M$. There are positive real weights $\lambda_0,\ldots,\lambda_{q-1}$, depending only on $\alpha,M,q$, such that
$$
 \sum_{k=0}^{q-1}\lambda_k W(k)^m=[m=0]\quad (-M\le m\le M),\qquad
 \boxed{\displaystyle |q\lambda_k-1|\le\frac{2\pi M}{q-2\pi M}.}          \tag{1}
$$
In particular these are probability weights. The proof supplies a convergent construction.

The calibration $\delta=1-\rho$ of the [Jacobi model](ANGLE.md) gives an unexpected second comparison.
$$
 \frac{2\pi}{2000-2\pi}>\delta>\frac{2\pi}{2080-2\pi}.
$$
Among oversampling factors restricted to multiples of 80, the first for which the **bound** in (1) guarantees relative weight error at most $\delta$ is $26\cdot80$. The same comparison holds at the actual convergent denominators $2001,2081$ when $M=1$. This concerns a sufficient universal estimate. Better rules can occur before this crossing. In particular the first continued-fraction denominator at or above $2080M$ need not be close to $2080M$.

### The derivative identity

Use normalized Lebesgue measure on $\mathbb R/\mathbb Z$. For a trigonometric polynomial $f$ of degree at most $M$,
$$
 f'(u)=\sum_{j=0}^{2M-1}c_j f(u+t_j),\qquad
 t_j=\frac{2j+1}{4M},\qquad
 c_j=\frac{\pi(-1)^j}{2M\sin^2(\pi t_j)},\qquad
 \sum_j|c_j|=2\pi M .
$$
Indeed take $c_j=(2M)^{-1}\sum_{m=1-M}^{M}2\pi i m\, e^{-2\pi i m t_j}$. Orthogonality on the shifted grid gives the required derivative on these frequencies. At $-M$ both the sampled mode and its required multiplier are the negatives of those at $M$. Differentiating the sum $e^{-\pi i t}\sin(2\pi M t)/\sin(\pi t)$ and taking $-1/(2M)$ times the derivative at $t_j$ gives the displayed real coefficients. The mode $M$ has samples $i(-1)^j$, so the absolute sum follows as well.

### From samples to an integral

As $k$ runs through $0,\ldots,q-1$, $kp/q$ runs through the equally spaced grid modulo 1. Each $k\alpha$ is displaced from its grid mark by less than $1/q$, all in the same direction, since $|\alpha-p/q|<1/q^2$. Assign each grid mark the interval of length $1/q$ starting there in that direction, using the grid mark as the included endpoint. This partitions the circle into cells $I_k$, each containing its tag $k\alpha$. Write $\tau(t)=k\alpha$ on that cell, with integration inside the cell interpreted on a lift.

On integrable periodic functions put
$$
 (Kg)(t)=\int_{\tau(t)}^t\sum_j c_j g(u+t_j)\,du .
$$
Integrating over each cell counts each integration point there with multiplicity in measure at most $1/q$. Summing cells and using translation invariance gives
$$
              \|K\|_{1\to1}\le \beta=2\pi M/q<1 .
$$
For the band-limited $f$ the derivative identity gives $(I-K)f=f\circ\tau$. Therefore
$$
 f=\sum_{n\ge0} K^n(f\circ\tau),\qquad
 \lambda_k=\int_0^1\sum_{n\ge0} K^n{\bf1}_{I_k}(t)\,dt .
$$
The series converges in $L^1$. Its first term for each weight is $1/q$, and the remaining terms cost at most $\beta/(q(1-\beta))$. This proves (1), with positivity since $\beta<1/2$. Truncating after $n=N$ leaves weight error at most $\beta^{N+1}/(q(1-\beta))$. The contraction acts on interpolation of a finite height spectrum. It gives no contraction on the unbounded lattice discrepancy without additional input.

## An actual minimum for the first harmonic

**PROVED.** For $M=1$ the smallest number $N$ of consecutive nodes $W(0),\ldots,W(N-1)$ admitting exact integration with $|N\lambda_k-1|\le\delta$ is **80**. Here there is no convergent restriction. A translated run gives the same answer.

Indeed the weights can alter the uniform first harmonic by at most $\delta$. For $N\le79$ its absolute value is
$$
 \frac{\sin(N\pi/T)}{N\sin(\pi/T)}
 \ge \frac{2\min(N,T-N)}{N\pi}\ge \frac{2}{79\pi}>\delta,\qquad T=80C .
$$
For $N=80$ center the phases $\phi_k=2\pi(k-(N-1)/2)/T$. Write $u_j=N^{-1}\sum_k\cos(j\phi_k)$ and $v=(1+u_2)/2$, the mean square of the cosines. For $j=1,2$ the geometric sum gives
$$
 |u_j|=\frac{|\sin(Nj\pi/T)|}{N\sin(j\pi/T)}
       \le\frac{\pi(T-N)}{2N}<0.0008 .
$$
Use $c=-u_1/v$ and
$$
              \lambda_k=\frac{1+c\cos\phi_k}{N(1+cu_1)} .
$$
Symmetry kills the sine, the choice of $c$ kills the cosine, and the denominator normalizes the total. Since $|c|<0.00161$, the maximum relative deviation is below $0.00162<\delta$. This exact minimum for degree one illustrates how conservative the all-degree bound can be.

## Two ways to slice the same integer ball

Let $B_X=\{v\in\mathbb Z^3:\|v\|^2\le X\}$, $X\ge1$, and
$$
        F_\ell(k;X)=\sum_{v\in B_X}W(k)^{\ell(v)} .
$$
Take $M=\lfloor\sqrt{3X}\rfloor$. For both $\ell(v)=v_3$ and $\ell(v)=v_1+v_2+v_3$ every height has absolute value at most $M$. By (1), with the **same weights**,
$$
\begin{aligned}
 \sum_k\lambda_k F_{v_3}(k;X)&=1+4G(X),\\
 \sum_k\lambda_k F_{v_1+v_2+v_3}(k;X)&=1+6E(X/2).
\end{aligned}
$$
Here $G,E$ are the [Gaussian and Eisenstein counts](MASK.md). Indeed the second central plane has coordinates $(u,v,-u-v)$ of squared length $2(u^2+uv+v^2)$. At $k=0$ the two weighted sums before averaging are the same ordinary ball count. The extra heights are essential. A bound for the total alone does not by this argument bound either equator.

There is also an exact unweighted relation. Write $A(t)=1+4G(t)$ and $B(t)=1+6E(t)$ for $t\ge0$. Then
$$
 |B_X|=\sum_{|z|\le\sqrt X} A(X-z^2)
   =\sum_{|s|\le\sqrt{3X}}
 \begin{cases}
  B(Y_s/3),&3\mid s,\\
  (B(Y_s)-B(Y_s/3))/2,&3\nmid s,
 \end{cases}
 \qquad Y_s=(3X-s^2)/2.                                            \tag{2}
$$
For the diagonal slice put $s=x+y+z$, $a=x-y$, $b=y-z$. The triple is integral exactly when $a-b\equiv s\bmod3$, and $3(x^2+y^2+z^2)=s^2+2(a^2+ab+b^2)$. The sublattice $a-b\equiv0\bmod3$ is the image $(a,b)=(u-v,u+2v)$ of determinant three, multiplying the form by three. Negation exchanges the other cosets. This proves (2).

For either slicing, replacing each slice by its area divided by the covolume gives $4\pi X^{3/2}/3+O(\sqrt X)$. For the axis sum use $\pi(X-z^2)$, and for the diagonal sum use $\pi(X-s^2/3)/\sqrt3$. Integrate the quadratic over unit cells centered at integers. The per-cell error is bounded, and the two end cells cost $O(\sqrt X)$ in total. Thus a sphere error $O_\epsilon(X^{1/2+\epsilon})$ is equivalent to cancellation at that scale in either sum of slice errors. Even a bound $O_\epsilon(X^{1/4+\epsilon})$ for every individual slice leaves $O_\epsilon(X^{3/4+\epsilon})$ by direct summation. This identifies the missing cancellation across heights.

The hyperbola $mn\le X$ of the Dirichlet problem is a separate split quadratic form. The change $(u,v)=(m+n,m-n)$ gives $u^2-v^2\le4X$, $u>|v|$ and $u\equiv v\bmod2$. The [switch identity](MASK.md) links this count to the equators. Spherical rotation, Euclidean translation and hyperbolic motion can also act on the four count coefficients by matrix exponentiation as shown there.

**Reproduction.** [sphere.py](sphere.py) checks (2) by direct triples for every integral cutoff through 2000. It checks the oversampling inequalities with rational enclosures and the derivative formula on finite modes numerically as a diagnostic. See [sphere.out](sphere.out).
