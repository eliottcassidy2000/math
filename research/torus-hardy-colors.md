# Disjoint prime sets with the same moment exponents

**PROVED, deterministic reduction.** For the actual disk one can
fix countably many disjoint sets of split primes. Each set alone,
with a positive change of weights, tests Hardy. The same sets work
for every fixed even order and every Cassidy scale. There is a
finite algorithm for the color of each prime if we take an explicit
smooth cutoff. It requires enormous finite sums.

Use the definitions $S$, $\mathcal D$, $C$, $\beta$, $V_d$ and
$E_p$ in [the positive comparison](torus-hardy-positive.md).
In particular the measuring region is $t\ge1$, $1/2\le M\le t$,
$t\sqrt M\le X$, and the measure is $\sqrt M\,dt\,dM/M$.
Let $\mathcal P$ be the primes $1\bmod 4$ greater than $L\ge17$.
There exist pairwise disjoint subsets $\mathcal P_h\subset\mathcal P$
for integers $h\ge1$ such that, writing
$$
 G^{(h)}_M(t)=
 \sum_{\substack{m\in\mathcal D\\\ell\mid m\ \Rightarrow\
                  \ell\in\mathcal P_h\ \text{for all prime }\ell}}
        \phi(m/M)r_2(m)m^{-1/4}e(t\sqrt m),
$$
for every fixed even $p\ge2$ and all $X=C^k\ge4$ we have
$$
 \boxed{\quad
  e^{-A_p\sqrt h}(\log X)^{-A_p}
     \le \frac{E_p(G^{(h)},X)}{E_p(S,X)}
     \le e^{A_p\sqrt h}(\log X)^{A_p}.
 \quad}                                                             \tag{1}
$$
Constants may depend on $L$ and the profile. In particular the
comparison is uniform up to logarithmic powers for
$1\le h\le(\log\log X)^2$. For $h\le(\log X)^{2-\eta}$, with
fixed $0<\eta<2$, the loss is $X^{o(1)}$ uniformly. Every fixed
color has at most $M^{1/2+o(1)}$ active labels per band and attains
the exponent $1/2$ along a sequence. Only the unit label is shared.

**OPEN.** It suffices to prove $E_p(G^{(h)},C^k)\ll_p C^{k(1+\beta)}$
for one color along unbounded even orders. In fact the color can
vary with $p,k$ subject to $h\le(\log X)^{2-\eta}$ for large $X$.
The criterion follows from (1) and the
[rectangle argument](torus-hardy-positive.md#why-the-cap-tests-hardy).
A failure of the bound for the disk by a fixed power on these caps
would be visible in **every** such color on the same caps, up to a
subpower loss. No alignment of the maximizing times is asserted here. By
[regrouping the colors](torus-hardy-synchronized.md), we can
also force near equality at one common point.

## A uniform comparison in expectation

Temporarily assign each $\ell\in\mathcal P$ independently a color
in $\{1,\ldots,\lfloor\sqrt\ell\rfloor\}$, with probability
$1/\sqrt\ell$ for each, and leave it unused with the remaining
probability. For fixed $h$ this is exactly the critical prime law
of the [one-set proof](torus-hardy-positive.md#one-random-set-for-every-order)
with small primes through $\max(L,h^2)$ removed. The color
indicators at one prime need not be independent.

Let $f_h$ be the squarefree sum with this larger cutoff before
selection, with the original $m^{-3/4}$ factor. Use the norm
$\|g\|=E_p(g,X)^{1/p}$. For $W=\|G^{(h)}\|>0$ the proof of
(5) and the log-norm calculation there give
$$
        \mathbb E W \ll_p (\log X)^{B_p}\|f_h\|,\qquad
        \mathbb E W^{-1}\ll_p (\log X)^{B_p}/\|f_h\|.                \tag{2}
$$
Indeed the first inequality follows by taking the $p$th root of
the moment bound. For the second put $Z=\log W$. The positive
exponential estimate on $Z-\mathbb EZ$ and
$\|f_h\|\le\mathbb EW$ give
$e^{-\mathbb EZ}\le (\log X)^{O(1)}/\|f_h\|$ up to a constant.
Use the negative exponential estimate too. Both bounds are uniform
in $h$ since the prime sums are only shortened. The unit label
makes the norms positive for every assignment.

The original Euler comparison costs at most $\exp(O_L(1+\sqrt h))$
in either direction. In fact starting at the original squarefree
cutoff, for each additional prime removed one divides by the
operator $1+2\ell^{-3/4}V_\ell$. Its norm and its inverse norm
are at most $\exp(O_L(\ell^{-3/4}))$ by contraction. Even summing
over all integers up to $h^2$ gives $O(\sqrt h)$ in the exponent.

## Fixing all choices by finite operations

Include the following positive quantities $Y$ in one list.

* For every $h,k,d\ge1$ take $W$ and $W^{-1}$ at $p=2d$,
  $X=\max(4,C^k)$.
* For every $h,j\ge1$ let $N$ count the squarefree integers
  $2^j\le m<2^{j+1}$ whose primes all have color $h$.
  Let $P$ count just the primes in that interval of color $h$.
  Include $1+N$ and $(1+P)^{-1}$.

For $W^{\pm1}$ put $w=(hkd)^{-2}$ and for the other two put
$w=(hj)^{-2}$. Use the nonnegative potential
$$
                         U=\sum_Y w\,Y/\mathbb E Y.                 \tag{3}
$$
Every summand depends on finitely many colors, and
$\mathbb EU=\sum_Y w<24$ by the elementary integral bound
$\sum n^{-2}<2$. At step $i$ consider the possible assignments
at the $i$th prime in increasing order. Take a child for which
the conditional mean of $U$ increases by at most $2^{-i}$.
The weighted mean of the child values equals the parent, so this
is possible. For a deterministic rule approximate every child
mean to absolute error $2^{-i-2}$, then take the least color
minimizing these rational approximations, numbering unused as 0.

Here are details ensuring the rule uses only finite input.
For a prefix of probability $b>0$, the omitted portion of the
conditional expectation is at most $b^{-1}$ times the tail of
$\sum w$. Thus a sufficiently large rectangular truncation is
effective by $\sum_{n>n_0}n^{-2}\le1/n_0$. Every retained
expectation uses only finitely many independent choices, with
explicit algebraic probabilities. For instance a rational upper
bound on $2X^{2/3}$ suffices to cut off the relevant primes for
$W$. For computability choose
$$
   u(v)=\begin{cases}\exp(-1/v)&v>0,\\0&v\le0,\end{cases}
   \qquad \chi(v)=\frac{u(2-v)}{u(2-v)+u(v-1)},\qquad
   \phi(v)=\chi(v)-\chi(2v).
$$
The compact integrals for $W$ use $1/2\le M\le X^{2/3}$,
$\max(1,M)\le t\le X/\sqrt M$. They can be enclosed to arbitrary
precision by interval subdivision. The function $u$ is monotone,
the displayed denominator is positive and the finite elementary
integrands are continuous. Positive norms and expectations
permit division by refining enclosures. The formula for $C$
uses the [rounded rational calibration](torus-cassidy-constant.md#the-named-constant).
No test for equality of real numbers or decision about Hardy is
needed.

Along this deterministic branch all prefix means are below 25.
Once a quantity is fixed, its summand in (3) is bounded by the
prefix mean. Hence $Y\le25 w^{-1}\mathbb E Y$ for every entry.
Use (2) in both directions and $k\asymp\log X$ to obtain (1),
absorbing the polynomial in $h$ into the exponential.

Finally $\mathbb EN\ll2^{j/2}$ since each allowed integer survives
with probability $m^{-1/2}$. Put $\mu=\mathbb EP$. Independence
across primes gives
$$
 \mathbb E(1+P)^{-1}
  =\int_0^1\prod_{\ell}(1-(1-v)\Pr(\ell\text{ has color }h))\,dv
  \le \int_0^1 e^{-(1-v)\mu}\,dv\le 1/\mu
$$
when $\mu>0$, with the product over the primes in the interval.
Consequently $N\ll (hj)^2\,2^{j/2}$ and
$1+P\ge\mu/(25(hj)^2)$. The
[split-prime divergence argument](torus-hardy-positive.md#why-taking-still-fewer-primes-fails-for-these-weights)
gives $\mu\ge2^{j(1/2-o(1))}$ along a sequence for each fixed
color. These estimates prove the support claims.

**Boundary of the argument.** Disjoint supports are useful because
they force a common growth exponent on many distinct sums.
They do not assert orthogonality of their large values in the
time variable. Estimating one of the absolute moments in (1)
still requires cancellation of its radical phases. The
[finite checks](../04-computation/experiments/torus_hardy_positive.txt)
include the prefix rule in a toy instance.
