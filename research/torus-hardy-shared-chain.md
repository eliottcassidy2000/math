# Requiring every depth to be a shared tournament return

**PROVED with cited inputs.** We can impose both angular tests at
**every** depth in the [recursive sum](torus-hardy-chain.md).
The family of eligible roots may have vanishing density. No
Diophantine lower bound on either angle is needed. This is a
distributional result. A uniform upper bound at exceptional roots
remains **OPEN**.

## Statement

Use the [two turns, normalization and filter](torus-hardy-moments.md#setup-and-main-estimates).
Here we use the prefix $1\le j\le J$, not a dyadic block. Let
$L=L(J)\to\infty$ be any integer sequence with $L=o(\log J)$,
and define
$$
 \begin{aligned}
  \mathcal D&=\{1\le j\le J:
    1-\cos(2\pi\,8000^s j\omega_i)\le\delta
           \text{ for }i=1,2,\ 0\le s<L\},\\
  Z_j&=\frac1{\sqrt L}\sum_{s=0}^{L-1}Y_{8000^s j},
  \qquad v=\frac1{2\pi^2}\sum_{n\ge1}\frac{b(n)^2}{n^{3/2}} .
 \end{aligned}
$$
Then $|\mathcal D|\gg_\delta J\,8000^{-2(L-1)}=J^{1-o(1)}$
in the sense of a lower bound. Under uniform sampling in
$\mathcal D$,
$$
       \boxed{Z_j\Longrightarrow \mathcal N(0,v),\qquad
           \mathbb E_{\mathcal D}|Z_j|^p
                 \longrightarrow \mathbb E|\mathcal N(0,v)|^p
                      \quad(0<p<262/27).}                            \tag{1}
$$
The distribution and moment statements in (1) retain **every**
eligible root. As in the [large-value proof](torus-hardy-peaks.md),
the interval extends conditionally to $0<p<836/83$ under the
[Cen–Gao–Zhang–Zhang estimate](https://arxiv.org/abs/2610.21730).
Set
$$
  R=(\delta J)^{2/3},\quad H=\max(\sqrt{\log R},128 L\log 8000).
$$
For some common $B\subset\mathcal D$ of relative size
$O(\exp(-H/8))$, uniformly for even
$2\le p\le\frac14\sqrt{\log_2((\log R)/H)}$,
$$
   \mathbb E_{\mathcal D}[\mathbf1_{j\notin B}|Z_j|^p]
      =(1+o(1))\mathbb E\left|
             L^{-1/2}\sum_{s<L} S(T^s U)\right|^p
      \le(C_0\sqrt p)^p.                                            \tag{2}
$$
In (2) the comparator is the actual phase model at length $L$.
No Gaussian asymptotic at growing orders is assumed. The upper
order tends to infinity even for depths just below logarithmic.
For example $L=\lfloor\sqrt{\log J}\rfloor$ permits orders
of size $\sqrt{\log\log J}$.

## Finding the roots without multiplying densities

Let $a=\arccos(\rho)/(2\pi)>0$. Partition each circle into
$Q=\lceil 8000^{L-1}/a\rceil$ equal intervals. Two points of
$\{j\omega:0\le j\le J\}$ in the same box have an index
difference passing both gates at every depth. By Cauchy–Schwarz
the number of unordered pairs of distinct indices in common
boxes is at least $((J+1)^2/Q^2-(J+1))/2$. Each positive
difference has at most $J+1$ representations. This proves the
lower bound, in particular $|\mathcal D|/J\gg_\delta e^{-H/64}$.
The use of differences explains the prefix and avoids assuming
a uniform recurrence time to shrinking targets. It gives no
corresponding lower bound in every translated block.

## Selecting a shrinking union of angular intervals

We need a uniform version of the angular selection step. For
arbitrary $\alpha$ and any arc $I_0$ the sequence
$\mathbf1_{\{j\alpha\bmod1\in I_0\}}$, $1\le j\le J$, is a
sum of terms
$$
            c\,e^{2\pi i vj}\mathbf1_{j\in K}
$$
with $K$ an integer interval and total absolute coefficients
$O(\log(2J))$. To see this, by pigeonholing choose a reduced
fraction $u/q$ with $1\le q\le J$ and
$|\alpha-u/q|\le1/(qJ)$. On replacing $\alpha$ by $u/q$ the
gate is an interval of residues in $ju\bmod q$ up to a possible
wrap. Its normalized finite Fourier coefficients have absolute
sum $O(\log(2q))$ by the geometric progression bound. Only
$O(1)$ residues within distance $1/q$ of the two endpoints
can need correction. On each of these, the drift
$j(\alpha-u/q)$ is monotone and travels at most $1/q$, so the
correction uses a bounded number of intervals in $j$ times the
single residue indicator, whose Fourier norm is one. This also
allows closed endpoints and singletons.

For each coordinate all $L$ requirements cut the circle at
$O(\sum_{s<L}8000^s)$ endpoints. Expand its allowed intervals
by the preceding result and multiply the expansions for the two
coordinates. Intervals intersect in intervals. Thus the indicator
of $\mathcal D$ has such a representation with total absolute
coefficients $O(8000^{2L}\log^2(2J))=R^{o(1)}$.
A product of estimated angular densities would not give this
control of the oscillatory sums.

## Transfer and the small indices

Take $M=\lfloor e^H\rfloor$ and let
$Z_{j,M}=L^{-1/2}\sum_{s<L}S_{s,M}(j)$ and
$Z_M^*=L^{-1/2}\sum_{s<L} S_M^*(T^s U)$. For all integers
$1\le m\le\frac12\sqrt{\log_2((\log R)/H)}$,
$$
       \mathbb E_{\mathcal D} Z_{j,M}^m
            =\mathbb E (Z_M^*)^m +O(R^{-c})                          \tag{3}
$$
with some absolute $c>0$ for sufficiently large $J$.
Indeed the [mixed radical bound](torus-hardy-chain.md#mixed-frequencies-at-different-powers-of-400)
uses $2^{m^2+2m}\log(2m\sqrt M)=o(\log R)$, which still holds.
The absolute coefficient sum $(C_1\sqrt L M^{1/4})^m$ is
$R^{o(1)}$. Nonzero frequencies have magnitude between
$R^{-o(1)}$ and $R^{o(1)}$.

For the indices $j>\sqrt J$ split into dyadic blocks of length
comparable to their lower endpoint $J_0$, down to $J_0\asymp\sqrt J$.
On any subinterval the same second derivative bound as
[(5) of the individual proof](torus-hardy-moments.md#reading-all-depths-from-the-root)
with denominator $J_0$ holds, since shortening the summation
interval only decreases the first term in the unnormalized bound.
With $R_0=(\delta J_0)^{2/3}\gg R^{1/2}$ the cost per nonzero
frequency is $O(J_0 R^{-1/4+o(1)})$ before division. The angular
expansion and $J/|\mathcal D|$ cost $R^{o(1)}$ in total.
For $j\le\sqrt J$ the trivial coefficient bound suffices.
The zero modes give exactly the main term, proving (3).

On the same large blocks, $400^{L-1}=R_0^{o(1)}$ and $M=R_0^{o(1)}$.
Equation (4) of the individual proof gives
$$
   \mathbb E_{\mathcal D}|Z_j-Z_{j,M}|^2
      \ll_\epsilon \frac J{|\mathcal D|}
          L\left(M^{-1/2+\epsilon}+R^{-c'}\right)                   \tag{4}
$$
for some $c'>0$. Here the contribution of the small indices
$j\le\sqrt J$ is absorbed in the second term. Indeed
$P(x)=O(1+\sqrt x)$ gives $|Z_j|\ll J^{o(1)}j^{1/3}$ there,
whose squared sum is at most $J^{5/6+o(1)}$. This proves
untrimmed convergence in distribution by (3), the model limit
and moment argument of [the chain proof](torus-hardy-chain.md#gaussian-limit-on-the-actual-shared-returns).
It also gives (2). Take $B$ to be the roots with
$|Z_j-Z_{j,M}|>M^{-1/16}$. By (4) their relative count is
$\ll_\epsilon L\exp((1/64+1/8-1/2+\epsilon)H)\ll e^{-H/8}$.
Use Cauchy–Schwarz and (3) at $2p$ on $B$ and the uniform
$L^p$ tail bound (4) of the chain proof for replacing $Z_M^*$
by the full phase sum. All resulting errors are negligible relative
to $v^{p/2}$.

## Keeping all terms at fixed orders

For $p_0=262/27$, or the stated conditional replacement,
$\|Z_j\|_{p_0,\mathcal D}\ll_\epsilon R^\epsilon$ by the
[peak estimate](torus-hardy-peaks.md#moment-range-and-the-remaining-obstruction).
Indeed each list of descendants is a subset of $1\le i\le8000^sJ$.
Sum the unconditioned bounds on dyadic blocks and pay at most
$8000^L J/|\mathcal D|=R^{o(1)}$ in the averages and $\sqrt L$
in the triangle inequality.

For this last step use a power cutoff $M'=\lfloor R^{1/100000}\rfloor$.
The proof of (3) at $m=12$ still works. Directly, an algebraic
norm of degree at most $2^{12}$ and conjugates bounded by
$12\cdot400^L\sqrt {M'}$ gives $|h|\ge R^{-0.021}$ for nonzero
frequencies for sufficiently large $J$. The coefficient loss is
$R^{3/100000+o(1)}$, so a power saving remains even on the
smallest large block. Thus $\|Z_{j,M'}\|_{12,\mathcal D}=O(1)$.
The proof of (4) with $M'$ gives a power saving in $L^2$ since
the density loss is subpower. Interpolating as in the
[individual argument](torus-hardy-moments.md#untrimmed-convergence-below-the-peak-threshold)
gives uniform integrability below $p_0$. This completes (1).

A chain selected by imposing all gates is a much smaller family
than the roots of the original pointwise criterion. Its Gaussian
limit neither bounds its largest individual error nor guarantees
that an arbitrary shared root has a shared child. The
[exact finite replay](../04-computation/experiments/torus_hardy_moments.txt)
includes both possibilities, at roots 18532 and 18533.
