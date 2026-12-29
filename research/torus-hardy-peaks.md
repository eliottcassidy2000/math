# Counting large circle errors on the tournament grid

**PROVED with cited analytic inputs.** Use the
[grid and four-count operator](torus-hardy-grid.md). Write
$P(x)=N(x)-\pi x$ with $x$ the squared radius. Put
$$
 X=(\delta J)^{4/3},\qquad x_j=(\delta j)^{4/3},\qquad
 Y_j=x_j^{-1/4}LP(x_j),\qquad J<j\le 2J.
$$
Thus $J\asymp X^{3/4}$. The bounds hold on the full grid and on
any subset $\mathcal S$ of these indices, including shared returns.
They apply unchanged to $P$ in place of $LP$ and to any fixed
finite linear combination of $P(qx)$ with fixed $q>0$.

For $u\ge1$ and any $\epsilon>0$,
$$
 \boxed{\#\{j\in\mathcal S:|Y_j|\ge u\}
 \ll_\epsilon X^\epsilon
 \left(X^{1/4}u^{-2}+X^{3/4}u^{-2-b}\right),\qquad
 b=\frac{871936}{94971}>9.}
 \tag{1}
$$
The simpler classical choice $b=9$ gives powers $-2$ and $-11$.
At $u=J^\xi$ the two powers of $J$ in (1), up to an arbitrary
$\epsilon$ loss, are $1/3-2\xi$ and $1-(2+b)\xi$.

## How the square-root phases enter

Take $V=u X^{1/4}$ and any $V$-separated set of real $y_i\asymp X$
with $|P(y_i)|\ge V$. We can assume $V\le X^{1/3}$ for large $X$
by the pointwise bound below. Fix $0<\eta<\min(10^{-4},\epsilon/200)$
and put $N_0=\lceil X^{1+4\eta}/V^2\rceil$. With $r_2(n)$ counting
ordered signed representations by two squares, the
[truncated circle formula, Popov, (1.5)–(1.8)](https://doi.org/10.1070/IM8341)
gives
$$
 P(y)=-\frac{y^{1/4}}{\pi}\sum_{n\le N_0}
     \frac{r_2(n)}{n^{3/4}}\cos(2\pi\sqrt{ny}+\pi/4)
     +O_\eta(X^{1/2+\eta}N_0^{-1/2}+N_0^\eta).
$$
The error is $o(V)$. A half-weight convention at integer $y$ costs
$O_\eta(X^\eta)$ by $r_2(n)\le4d(n)$. Write $e(z)=\exp(2\pi i z)$.
Assign each $i$ one dyadic interval $I=[M,2M)\cap[1,N_0]$
where the sum with $e(\sqrt{ny_i})$ in place of the cosine
has modulus $\gg V X^{-1/4}/\log X$.

Fix such an interval and restrict $y_i$ to a subinterval of length
$H\le X$. Let $R$ be the number of these points. With
$S_{ij}=\sum_{n\in I} e((\sqrt{y_i}-\sqrt{y_j})\sqrt n)$,
$$
 R V^2\ll_\eta X^{1/2+3\eta} M^{-1/2}
       \left(M+\max_i\sum_{j\ne i}|S_{ij}|\right).       \tag{2}
$$
Indeed the squared norm of the coefficient vector is
$\ll_\eta X^{2\eta}M^{-1/2}$ and the Gram matrix of the phase
vectors has operator norm bounded by its maximum absolute row sum.
The remaining $X^\eta$ absorbs squared logarithms.

Use an exponent pair $(\kappa,\lambda)$ satisfying
$2\lambda-\kappa=1$. The classical pair $(2/9,11/18)$ follows
by applying $A,B,A,B$ in that order to $(1/6,2/3)$.
For the sharper choice, apply $B(k,l)=(l-1/2,k+1/2)$ to each of
$$
 \left(\frac{4742}{38463},\frac{35731}{51284}\right),\qquad
 \left(\frac{18}{199},\frac{593}{796}\right)
$$
and give the first image weight $1961613/3487744$, the second
the complementary weight. This gives
$$
 \kappa=\frac{94971}{435968},\qquad
 \lambda=\frac{530939}{871936},\qquad b=\frac2\kappa.
$$
Here and below arbitrary small power losses are allowed.
See [Trudgian–Yang, Lemma 1.1](https://arxiv.org/pdf/2306.05599#page=3)
and the [exponent-pair definition, convexity, B process and examples](https://teorth.github.io/expdb/blueprint/exponent-pairs-chapter.html).

For $h=|y_i-y_j|>0$, set $T=\tfrac12\sqrt M|\sqrt{y_i}-\sqrt{y_j}|$.
Then
$$
 |S_{ij}|\ll_\eta
 X^\eta\left(\frac{h}{\sqrt{XM}}\right)^\kappa M^\lambda
 +\frac{\sqrt{XM}}h .                                      \tag{3}
$$
For $T\ge M$ apply the exponent pair to $TF(n/M)$ with
$F(t)=2\sqrt t$, so $F'(t)=t^{-1/2}$ exactly. The other sign
is its conjugate. For $T\le M/2$ the derivative with respect to
$n$ lies between $T/(\sqrt2 M)$ and $T/M$ in absolute value,
so the first derivative test gives $O(M/T)$. For
$M/2<T<M$ the second derivative has size $\asymp1/M$ and the
second derivative test gives $O(\sqrt M)$. This fits (3)
since $\lambda\ge1/2$.

After the prefactor in (2), the power of $M$ in the first term of
(3) is $\lambda-(1+\kappa)/2=0$. For the second term use
$\sum_{j\ne i}h^{-1}\ll (\log X)/V$ by spacing. The diagonal
contributes $\ll X^{1+5\eta}/V$ since $M\le N_0$. Consequently
$$
 RV^2\ll_\eta X^{10\eta}\left(X/V+R X^{(1-\kappa)/2}H^\kappa\right).
$$
Choose $H=\min(X,X^{1/2-100\eta}u^b)$. The coefficient of $R$
on the right is $O_\eta(X^{(10-100\kappa)\eta}V^2)=o(V^2)$.
Absorbing it, summing over $O(1+X/H)$ intervals and over
$O(\log X)$ dyadic labels gives
$$
 \#\{y_i\}\ll_\epsilon X^\epsilon\frac{X}{V^3}
       (1+X^{1/2}u^{-b})
  =X^\epsilon O_\epsilon(X^{1/4}u^{-3}+X^{3/4}u^{-3-b}).
 \tag{4}
$$

For each dilation select a maximal $V$-separated subset of its
large values. Every remaining large value lies within $V$ of a
selected one. The grid spacing at that dilation is
$\asymp X^{1/4}$, so the cost is $O(u)$ indices per point of (4).
A large linear combination forces one term to be large at a
fixed multiple of $V$. This changes only constants, with bounded
$u$ covered by the trivial count. This proves (1).

## Moment range and the remaining obstruction

Suppose $P(x)\ll_\epsilon x^{\theta+\epsilon}$ and set
$d=\theta-1/4>0$. Summing (1) over dyadic $1\le u\ll X^{d+\eta}$
with weight $u^p$, taking the losses small in terms of $p,\epsilon$,
gives for every fixed real $p>0$
$$
 \frac1J\sum_{j\in\mathcal S}|Y_j|^p
 \ll_{p,\epsilon} X^\epsilon
  \left(1+X^{(p-2)d-1/2}+X^{(p-2-b)d}\right).             \tag{5}
$$
For positive-density shared returns the denominator can equally be
their count. The $X^\epsilon$ bound holds up to and including
$p=\min(2+b,2+1/(2d))$.

* **PROVED with published inputs.** [Huxley's radius exponent
  $131/208$](https://doi.org/10.1112/S0024611503014485) means
  $\theta=131/416$ in squared radius. This gives $p\le262/27$.
  In particular the tenth moment restricted to $|Y_j|\le X^{1/16}$
  is $\ll_\epsilon X^\epsilon$ after division by $J$. For the full
  tenth moment this argument gives $O_\epsilon(X^{1/52+\epsilon})$.
* **CONDITIONAL on the cited preprint's pointwise estimate.**
  The [Cen–Gao–Zhang–Zhang preprint](https://arxiv.org/pdf/2610.21730#page=1)
  gives $\theta=209/670$ in this variable. This yields
  $p\le836/83$, including the full tenth moment. Either range of
  moments above uses only $b=9$.

**OPEN.** The two contributions to (1) are equal at
$u=X^{1/(2b)}$. For larger $u$ the first term dominates. Its
exponent comes from the diagonal and small derivatives in (2)–(3),
and improving $b$ alone leaves it in place. In particular (1)
allows even a single exceptional index in arbitrarily late blocks
throughout the range of present pointwise estimates. Neither the
grid identity $x_{8000j}=80\cdot2000\,x_j$ nor the positive density
of shared returns removes this possibility.
