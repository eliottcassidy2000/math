# One mixed residual for fixed-length progression-free maxima

**PROVED criterion. OPEN asymptotic.** Let $r_k(n)$ denote the maximum size of a subset of $[0,n)\cap\mathbb Z$ with no positive-step arithmetic progression of length $k$, for fixed $k\ge3$. A single signed average tests a four-parameter family of relative asymptotics under the stated growth condition. The raw counts recover the exponent and amplitude. The trend of the average then fixes the two correction terms. The missing assertion is that the average has the required form for the actual maxima. Even the family of shapes is a hypothesis.

The [frontier dossier](https://github.com/0thernes/erdos-142-frontier-dossier) gives a [fixed square-root residual](https://github.com/0thernes/erdos-142-frontier-dossier/tree/main/lab/power_residual), a [two-power test](https://github.com/0thernes/erdos-142-frontier-dossier/tree/main/lab/order_criterion) and a [square mean with a cubing sequence](https://github.com/0thernes/erdos-142-frontier-dossier/tree/main/lab/orbit_transfer). We mix the powers **before squaring**. This uses an extra mixed evaluation at $n^6$ and recovers the two individual dilation laws without assuming a separate limit along a cubing sequence. The proof is on paper.

The [sparse sampling theorem](erdos142-sparse-transferred-lengths.md) reduces the remaining pointwise test to a small adaptive set of lengths, including every exceptional shell.

## Statement

Use natural logarithms. On the positive tail set
$$
 F(n)=\log\frac n{r_k(n)},\quad x(n)=\log\log n,\quad
 Mf(n)=\frac{f(n^2)+f(n^3)}2,\quad \rho=\frac{MF}F .
$$
The residual at six lengths is
$$
 R=M^2F-\frac{(MF)^2}{F}
 =\frac{F(n^4)+2F(n^6)+F(n^9)}4
    -\frac{(F(n^2)+F(n^3))^2}{4F(n)}.
$$
Equivalently $FR$ is the determinant of the two rows $(F,MF),(MF,M^2F)$. It measures a change of growth ratio, with no prescribed power or logarithmic correction in the input.

**Theorem.** For each fixed $k\ge3$ the following are equivalent.

1. For some $t,C>0$ and real $\alpha,B$,
   $$
   r_k(n)\sim n(\log n)^{-\alpha}\exp(-C(\log n)^t-B).
   $$
2. $\limsup_{n\to\infty}\rho(n)>1$ and for some real $D,L$,
   $$
     \frac1N\sum_{n_0\le n\le N}R(n)=D\log\log N+L+o(1).
   $$

Here $n_0$ is any sufficiently large fixed starting index. For $k=3$ the limsup hypothesis is automatic by [Kelley–Meka](https://arxiv.org/abs/2302.05537). Thus only the signed average needs to be controlled there. For every $k$, a positive coefficient $D$ also makes the limsup automatic. The [unconditional signed bound](#an-unconditional-signed-bound-for-the-actual-maxima) at the end uses neither assumption.

When the test holds, write $c=(\log 2+\log 3)/2$. The recovery rules are
$$
 \lambda=\lim\rho(n)=\frac{2^t+3^t}2,\qquad
 \alpha=\frac{D}{(\lambda-1)^2},\quad
 B=\frac{L+2c(\lambda-1)\alpha}{(\lambda-1)^2},\qquad
 C=\lim\frac{F(n)}{(\log n)^t}.
$$
The first equation determines $t$ uniquely. In particular the previously used shift $+d\log\log n$ corresponds to $\alpha=-d$.

## 1. Finite interval estimates and removing the averaging

By [Szemerédi](https://doi.org/10.4064/aa-27-1-199-245), $F(n)\to\infty$. For $m\ge n$, partition into intervals of length at most $n$ to get
$$
 F(m)\ge F(n)-\log 2.
$$
For two progression-free sets $A\subset[0,n)$ and $B'\subset[0,m)$, the set $A+2nB'$ has size $|A||B'|$ and is progression-free in $[0,2nm)$. Indeed each second difference of low digits has absolute value less than $2n$ and is divisible by $2n$. Thus each digit sequence is an arithmetic progression and must be constant, allowing reversal. Three factors give $r_k(4n^3)\ge r_k(n)^3$ and hence $F(n^3)\le3F(n)+\log4$. Consequently for sufficiently large $n$ and $n\le m\le n^3$,
$$
 K^{-1}\le F(m)/F(n)\le K                                      \tag{1}
$$
for one absolute $K$. In particular $\rho$ is bounded and $\liminf\rho\ge1$.

For small relative shifts the oscillation tends uniformly to zero. The two copies $A,A+2h$ for a set of length $h$ give $r_k(3h)\ge2r_k(h)$. If $h\le n/3^j$ then $r_k(h)\le 2^{-j}r_k(n)$. Since $0\le r_k(n+h)-r_k(n)\le r_k(h)$, this gives the asserted oscillation for $F$ and also for $F(n^i)$ at each of the six fixed exponents. For $v^2/u$ the partial derivatives are bounded on $u>0$, $0\le v\le Ku$, so (1) gives the same property for $R-Dx$. Also $N^{-1}\sum_{n=3}^N x(n)=x(N)+o(1)$ by discarding $n<N/(\log N)^2$ and using uniform variation on the rest. The signed average condition is therefore equivalent to
$$
                 R(n)=Dx(n)+L+o(1).                             \tag{2}
$$
Indeed any fixed departure from $L$ by $R-Dx$ persists with the same sign and half its size on $[n,(1+\delta)n]$ for fixed sufficiently small $\delta>0$. Subtracting two prefix sums contradicts the mean limit.

## 2. An escaping sequence gives a uniform power lower bound

For any function $g$ define $Qg=M(Fg)/(MF)$, a weighted average over the square and cube children. Each weight is bounded below on a tail by (1). Two exact identities are
$$
 Q\rho=\rho+\frac{R}{MF},\qquad Q(1/F)=1/(MF).                \tag{3}
$$
We first show that (2) and the limsup condition imply $F(n)\gg(\log n)^a$ for some $a>0$.

If $D>0$, $R$ is eventually positive. The maximum child ratio then strictly exceeds its parent. In fact $MF(m)\ge F(m)-\log 2$, so
$$
 Q\rho(m)\ge1-\frac{\log 2}{F(m)}+\frac{R(m)}{KF(m)}>1
$$
eventually. Starting there and always choosing a maximum child gives a ray with ratios uniformly above one after the first step.

If $D<0$, we first need $x/F\to0$. Both child ratios at $m$ are at least $1-O(1/F(m))$ by the interval bound applied at the children. By (2) and (3),
$$
 \rho(m)\ge 1-O(1/F(m))+\frac{|D|x(m)}{2KF(m)}.
$$
Hence $F(m^3)\ge MF(m)-\log 2\ge F(m)+c_1 x(m)$ on a tail for some $c_1>0$. Iterating along the cubes of any sufficiently large base and comparing intermediate lengths by the interval estimate gives $F(m)\gg x(m)^2$.

For $D\le0$ take $q=1+\delta>1$ and arbitrarily large starts $n$ with $\rho(n)\ge1+2\delta$. Choose a maximum child each time, writing $n_j$ for the successive integers starting at $n$ (reset the index $n_0=n$ locally). Until a first ratio below $q$ the drop in one step is at most $|R(n_j)|/(MF(n_j))$. Since $n_{j+2}\ge n_j^4$,
$$
 F(n_{j+2})\ge MF(n_j)-\log2\ge q'F(n_j),\qquad q'=(1+q)/2
$$
whenever $\rho(n_j)\ge q$ and the start is sufficiently large. Also $F(n_1)\ge F(n)-\log2$. Thus the total possible drop up to and including that first crossing is bounded by
$$
 \frac{O(1)}{F(n)}
 \sum_{j\ge0}\frac{1+|D|(x(n)+j\log3)}{(q')^{\lfloor j/2\rfloor}}
 =o(1).
$$
Here the $D<0$ case uses the preceding quadratic estimate. This contradicts a drop of $\delta$.

In every case we now have a ray on which $F$ grows by a factor $q'>1$ every two steps, discarding a finite prefix. Since $\log n_{j+1}\le3\log n_j$, the interval estimate between successive ray points gives the desired lower bound with $a=\log(q')/(2\log3)$. Conversely any power lower bound implies $\limsup\rho>1$, since otherwise $M^jF(n)\le(1+\epsilon)^jF(n)$ from a large start, while every descendant has $F\gg 2^{aj}(\log n)^a$. This proves the stated use of Kelley–Meka.

## 3. The two extreme ratios must agree

Let $A=\limsup\rho$, $B_0=\liminf\rho$. Choose sequences tending to infinity on which these extremes are approached. For each pair of starts advance only the smaller until its first crossing of the larger. Choose maximum children when advancing the high ratio and minimum children when advancing the low one. The total adverse drift from a start $m$ is bounded by
$$
 \sum_{j\ge0}\frac{O(1+x(m)+j\log3)}{2^{aj}(\log m)^a}=o(1)
$$
by (2), (3) and the power lower bound. Consequently the resulting sequences still approach the two extremes, and their logarithms are within a factor three.

For each fixed finite word of square and cube operations the descendant ratios also approach the corresponding extremes. Indeed the weighted average of the two children of a high point tends to $A$ by (3), neither child can exceed $A+o(1)$, and each weight stays positive uniformly. This proves the assertion by induction, with the inequalities reversed for low points. Thus for each fixed $j$,
$$
 M^jF/F\longrightarrow A^j\quad\text{and}\quad B_0^j
$$
along the respective sequences. This follows by induction from $M^{j+1}F/F=\rho\,Q(M^jF/F)$.

Each common continuation preserves the ratio of the two logarithms. By (1) the paired readings of $F$ are within a factor $K$, uniformly in the word and length. Averaging and dividing by the initial readings gives $(A/B_0)^j\le K^2$ for every $j$. Hence $A=B_0=\lambda>1$.

## 4. From ratio convergence to additive accuracy

Fix $1<q<\lambda$ and start where all later ratios are at least $q$. By (3), $Q^j(1/F)\le q^{-j}/F$. Since $Q^j\rho(n)\to\lambda$, telescoping (3) gives
$$
 |\rho(n)-\lambda|
 \le\frac1{F(n)}\sum_{j\ge0}
 \frac{O(1+x(n)+j\log3)}{q^{j+1}} .
$$
Thus $(M-\lambda)F=O(1+x)$ and
$$
 (M-\lambda)^2F=R+\frac{((M-\lambda)F)^2}{F}=Dx+L+o(1).
$$
Since $Mx=x+c$, the affine function $P=\alpha x+B$ with the parameters displayed above has $(M-\lambda)^2P=Dx+L$. Put $G=F-P$ and $J=(M-\lambda)G$. Then $J=O(1+x)$ and $(M-\lambda)J=o(1)$. Iterating forward, $M^jJ(n)/\lambda^j\to0$ because $x$ grows at most linearly in $j$. Therefore, writing $\epsilon(n)=\sup_{m\ge n}|(M-\lambda)^2G(m)|$, we have
$$
 |J(n)|\le\epsilon(n)/(\lambda-1),\qquad
 H(n)=\lim_{j\to\infty}\lambda^{-j}M^jG(n),\qquad
 |G(n)-H(n)|\le\epsilon(n)/(\lambda-1)^2.                      \tag{4}
$$
The second bound is another geometric sum. The same limit defines $H$ using $F$ in place of $G$. Thus $H$ is nonnegative and nondecreasing, because the fixed additive monotonicity error for $F$ disappears after division by $\lambda^j$. Also $MH=\lambda H$.

## 5. The only monotone exact profile

Take $t>0$ with $(2^t+3^t)/2=\lambda$. Then $h(n)=H(n)/(\log n)^t$ is the average of its two children with fixed probabilities $2^t/(2\lambda)$ and $3^t/(2\lambda)$. It is bounded. From one fixed large base $b$ stop at the first descendant $z\ge Y>b$. The stopping depth is bounded for each $Y$, and $z<Y^3$. Repeated averaging gives $h(b)\ge H(Y)/(3\log Y)^t$.

Iterate the two fixed-probability averages from $n^2$ and $n^3$ to depth $j$. The descendants are indexed by the number of cube steps, with the two binomial laws shifted by one. Their total variation distance is the largest binomial atom by unimodality, tending to zero by Stirling's formula. Boundedness gives $h(n^2)=h(n^3)=h(n)$. Finally the ratios $2^i3^j/(2^{i'}3^{j'})$ with nonnegative integer exponents are dense in the positive reals because $\log2/\log3$ is irrational. For any large bases $m,n$, compare $H$ on such descendants with the ratio of their logarithms tending to one from either side. Monotonicity and invariance of $h$ imply $h(m)=h(n)=C$. The power lower bound and (4) give $C>0$.

This proves $F=C(\log n)^t+\alpha x+B+o(1)$, precisely the relative asymptotic. Conversely this profile gives $\rho\to\lambda>1$ and (2) by the squared-operator identity in section 4. Section 1 then returns the signed mean.

## Failure boundaries

A pure logarithmic correction can fool a curvature test without growth. For the scalar profile $F=x^3$, let $m_2=((\log2)^2+(\log3)^2)/2$. Expansion gives $R=-3c^2x-12cm_2+O(1/x)$ but $\rho\to1$. This example concerns scalar profiles only.

Conversely boundedness of the residual cannot substitute for convergence after affine subtraction. For $0<t<1$, take $F=(\log n)^t+\sin x$. Then $R=(M-\lambda)^2\sin x+o(1)$, a nonconstant sinusoid because the complex multiplier of $M$ on $\exp(ix)$ has modulus at most one and $\lambda>1$. The bounded oscillation prevents a relative equivalent of the stated form.

**OPEN.** For the true maxima one must show the signed residual admits an affine trend in $\log\log N$ with an $o(1)$ remainder, or find a different asymptotic profile. The six lengths occur in a single test, so separate estimates that lose their cancellation need not suffice. No convergence of this signed mean is assumed to follow from a construction lower bound or from a finite census.

## An unconditional signed bound for the actual maxima

**PROVED.** The following controls a normalized signed mean on the $\log\log n$ scale for every fixed $k\ge3$. It does not supply the affine trend on the original scale required above.

Write $N(x)=\lfloor\exp(\exp x)\rfloor$, $f(x)=\log F(N(x))$, $a=\log2$, $b=\log3$, $d_0=b-a$, and $\Delta_h f(x)=f(x+h)-f(x)$. For sufficiently large fixed $x_0$ and $T>x_0$, define
$$
 I(T)=\int_{x_0}^T
   \log\left(1+\frac{F(N(x))R(N(x))}{(MF(N(x)))^2}\right)\,dx,\qquad
 V(T)=\int_{x_0}^T|\Delta_{d_0}^2 f(x)|^2\,dx .
$$
The logarithm is defined since its argument is $FM^2F/(MF)^2>0$. For constants $c_2\ge c_1>0$ independent of $T$,
$$
           -c_2 V(T)-O(1)\le I(T)\le -c_1 V(T)+O(1).
$$
In particular $\limsup I(T)/T\le0$, and $I(T)/T\to0$ if and only if $V(T)/T\to0$. The signed integral stays bounded on the whole tail exactly when this second difference is square integrable. The relative asymptotic in the theorem implies square integrability because $f(x)=tx+\log C+O((1+x)e^{-tx})$ in that case.

### Proof by convexity

Let $Pu(x)=(u(x+a)+u(x+b))/2$ and $\mathcal L u=\log(P\exp u)$. Up to an integrable error the integrand of $I$ is $\mathcal L^2 f-2\mathcal L f+f$. Indeed for each fixed exponent $i=2,3,4,6,9$ the lengths $N(x+\log i)$ and $N(x)^i$ differ relatively by $O_i(1/N(x))$. The separated-copy estimate in section 1 gives an oscillation of $F$ at most $O_i(N(x)^{-\log_3 2})$ by taking $j=\lfloor\log_3 (N(x)/C_i)\rfloor$ for a sufficiently large constant $C_i$. Taking logarithms on a tail preserves that bound. All fixed shifts of $f$ used below differ from $f$ by bounded amounts by (1) and iteration.

Put $y(x)=f(x+b)-f(x+a)$ and
$$
 \phi(z)=\log((1+e^z)/2),\quad
 \psi(z)=z-\phi(z),\qquad j(z)=\log\cosh(z/2).
$$
Thus $\mathcal L f=Pf+j(y)$ and the increment of $\mathcal L f$ at the same two shifts is
$$
 y_1(x)=\phi(y(x+b))+\psi(y(x+a)).
$$
This uses the two representations $\mathcal L f(x)=f(x+a)+\phi(y(x))=f(x+b)-\psi(y(x))$ and cancellation at $x+a+b$. Therefore
$$
 \mathcal L^2 f-2\mathcal L f+f
  =(P-I_{\rm op})^2 f+(P-I_{\rm op})j(y)+j(y_1)-j(y)
$$
with $I_{\rm op}$ the identity. The first two terms integrate to $O(1)$ because the shift differences act on the bounded functions $(P-I_{\rm op})f$ and $j(y)$.

Define $U(z)=\int_0^z j'(s)\phi'(s)\,ds$ and $W(z)=\int_0^z j'(s)\psi'(s)\,ds$. Since $U+W=j$, the quantity
$$
   E(u,v)=U(u)+W(v)-j(\phi(u)+\psi(v))
$$
vanishes at $u=v$. On the bounded range of the increments,
$$
 \partial_u E=\phi'(u)\big(j'(u)-j'(\phi(u)+\psi(v))\big).
$$
This has the sign of $u-v$ and magnitude comparable to $|u-v|$, since $u-\phi(u)-\psi(v)=\psi(u)-\psi(v)$ and all three derivatives $\phi',\psi',j''$ are bounded above and bounded away from zero on the relevant compact interval. Integrating gives $E(u,v)\asymp(u-v)^2$. Set $u=y(x+b),v=y(x+a)$. The integral of $U(u)+W(v)-j(y(x))$ is $O(1)$ by bounded shifts. Finally $u-v=\Delta_{d_0}^2 f(x+2a)$, whose square integrates to $V(T)+O(1)$. This proves both inequalities.

**Boundary.** The weight, logarithm and normalization matter. Even the scalar profile $(\log n)^t+\sin(\log\log n)$ above has finite $V(\infty)$ despite failing the relative asymptotic. The inequality identifies a necessary regularity condition and a one-sided obstruction only.
