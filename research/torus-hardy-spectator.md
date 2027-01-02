# Two remaining factors under a probability determined by disjoint primes

**PROVED reduction.** The logarithmic exponent of the
[growing mixed integral](torus-hardy-synchronized.md#a-single-growing-order-is-enough)
equals the exponent of a single second moment under a varying
probability measure. Its test vector has the original positive
disk weights on a subset of labels. The measure uses only prime
colors absent from that vector. This gives three equivalent tests.

* The second moment can be restricted to the large eigenvalues
  of a matrix constructed from the measure.
* Instead one can test coprime pairs, including a full recursion
  by $80^a2000^b$ on one side. All its weights are genuine disk
  coefficients.
* At every scale one may erase arbitrary sets of up to
  $N^{3/2}$ ordered contacts per band of length comparable to $N$,
  or use a binary Walsh mask on the surviving test as specified below.

**OPEN.** The needed subpower bound for the positive vector in
the large eigenspaces remains unproved. The
[angular resonance count](torus-hardy-angular-resonance.md) gives a
limsup at most $297/2945$ on all three tests with the normalization
below. The [fixed-order entropy test](torus-hardy-alignment.md)
is equivalent to Hardy and involves the spectator groups alone.

## Probability and complement

Use $C,X=C^n,u=1+\lfloor\log_2 n\rfloor,r=2u,b=\lfloor n/u\rfloor$,
$K=u^{10}$, the cap $\mathcal H_X$, $d\mu$ and the original fine
groups $G_i$ from [the synchronization theorem](torus-hardy-synchronized.md#definitions-and-statements).
Use $f$ for the sum with the original disk weights on squarefree
labels supported on split primes greater than $b^4$. All functions
depend on the cap. Write $A_p=\int_{\mathcal H_X}|f|^p d\mu$.
Set
$$
   Z=\int_{\mathcal H_X}\prod_{i=1}^{u-1}|G_i|^2 d\mu,\qquad
   dP=Z^{-1}\prod_{i=1}^{u-1}|G_i|^2d\mu,\qquad
   R_n=A_r/A_{r-2}.
$$
Call the first $u-1$ groups spectators. All integrals above are
strictly positive by the unit label on an open region. The measure
$P$ is fixed before choosing the last pair of test factors.
It need not be probabilistically independent of those factors.

Delete from $f$ every label divisible by any prime of a spectator
group and call the result $g$. The prime cost is tiny. For a
single original color $h$, [the deterministic construction](torus-hardy-colors.md#fixing-all-choices-by-finite-operations)
bounds its prime count in $[2^j,2^{j+1})$ by
$O((hj)^2 2^{j/2})$. This remains true upon adding the extra
tests in the synchronization theorem. Hence
$$
  \sum_{\substack{\ell>b^4\\\ell\ {\rm spectator}}}\ell^{-3/4}
     \ll (u K)^3\sum_{2^j\ge b^4/2} j^2 2^{-j/4}
     \ll u^{35}/b=o(u^{-A})                                        \tag{1}
$$
for every fixed $A$. Indeed $u$ is logarithmic in $n$.
In the cap norm the operators $V_d F(M,t)=F(M/d,\sqrt d\,t)$
contract at every order including infinity, with zero extension
below $M=1/2$. The individual factors that delete these primes
are $(1+2\ell^{-3/4}V_\ell)^{-1}$. Expanding their product minus
the identity and using (1) gives
$$
             \|g-f\|_p=o(u^{-A})\|f\|_p
                   \quad (p=r-2,r,\infty).                         \tag{2}
$$

The relative error estimate for $G_i$ has size $u^{-2}$ in
both finite norms. Expanding the products and applying Hölder,
also when a group occurs twice, now gives
$$
  Z=(1+O(1/u))A_{r-2},\qquad
  \boxed{\quad Y_n=\int |g|^2dP=(1+O(1/u)) R_n.\quad}               \tag{3}
$$
The same holds for $\int G_j\overline{G_k}\,dP$ for unused
distinct groups $j,k$, with a complex relative error. This
explains how a signed mixed product yields a positive test even
though simultaneous alignment is allowed.

## Tracking the exponent at each cap

In fact
$$
 \frac{\log(1+Y_n)}{2\log X}
     =\frac{\log(1+|I_r|)}{r\log X}+o(1)
     =\frac{\log\|S\|_\infty}{\log X}+o(1).                          \tag{4}
$$
Here $S$ is the unrestricted disk band on this cap. For the
first comparison, by Hölder,
$$
       \|f\|_r^2 \mu(\mathcal H_X)^{-2/r}
             \le R_n\le\|f\|_\infty^2 .
$$
The volume is $O(X\log X)$. Moreover
$\|f\|_r=X^{o(1)}\|f\|_\infty$ in the two-sided sense. To see the
lower bound even at a boundary maximum, use coordinates
$(\log M,\log t)$ in which the cap is a convex polygon. Map a
fixed interior rectangle toward the maximum by a homothety of
ratio $X^{-3}$ centered there. Its image stays in the cap, has
measure $\gg X^{-6}$, and lies within $O(X^{-3}\log X)$ of the
maximum. Both log derivatives of $f$ are $O(X^2)$ by summing
absolute values, since $\sum_{m\le 2M}r_2(m)\ll M$ and each phase
costs $O(X)$. Also $\|f\|_\infty\ge4$. This proves the lower
bound after taking $r$th roots. Use
$I_r=(1+O(1/u))A_r$ from the synchronization theorem and its
two-sided Euler comparison in supremum norm to conclude (4).
All losses tend to zero after dividing logarithms by $\log X$.
This reasoning avoids any exchange of a fixed-order estimate
with a growing order.

## The positive dilation series

Write $d_{ab}=80^a2000^b=2^{4(a+b)}5^{a+3b}$ for $a,b\ge0$.
Define the new test function
$$
        g_+=\sum_{a,b\ge0}(a+3b+1)d_{ab}^{-3/4} V_{d_{ab}}g .        \tag{5}
$$
The subscripts $a,b$ here are local to this series. Only finitely
many terms survive at each cap. Each term uses exactly the
coefficient of the label $d_{ab}m$ in the disk expansion, because
$(m,10)=1$ and $r_2(d_{ab}m)=(a+3b+1)r_2(m)$.
The pair of exponents at 2 and 5 recovers $a,b$ uniquely.
In particular $d_{jj}=20^{4j}$ carries multiplicity $4j+1$.
The two paths $V_{80}V_{2000}$ and $V_{20}^4$ are one operator,
counted once. Only the norm bound is needed, so the recursion
can be stopped at **any** depth retaining $(0,0)$.

Put $x=80^{-3/4}<1/26$ and $y=2000^{-3/4}<1/290$. The total
nonidentity cost satisfies
$$
  c=\frac{1}{(1-x)^2(1-y)}+\frac{3y}{(1-x)(1-y)^2}-1
       <\frac{1004087}{10440125}<0.097 .
$$
This bounds $\|g_+-g\|_r/\|g\|_r$. Hölder with the spectator
factors bounds
$$
           \left|\int\overline g(g_+-g)\,dP\right|
                  \le(c+o(1))R_n.                                \tag{6}
$$
The operator comparison is made **before** introducing the
probability. No invariance of $P$ under dilation is assumed.

Expand $\overline g\,g_+$ at fixed $(M,t)$ and keep pairs of
labels with gcd one. Call the real part of its integral $T_n$.
Then
$$
                      |T_n-Y_n|\le(c+o(1))R_n .                    \tag{7}
$$
Indeed use Möbius inversion for shared primes. The first label
already excludes 2 and 5. For squarefree $D$ of allowed primes
let $g[D]$ and $g_+[D]$ keep multiples of $D$. On $g$ the
forced-divisor norm costs
$\prod_{\ell\mid D}c_\ell$, $c_\ell=2\ell^{-3/4}/(1-2\ell^{-3/4})$,
by [the Euler expansion](torus-hardy-positive.md#centering-the-error-without-changing-the-positive-mean).
The operator in (5) commutes with this restriction since
$(D,10)=1$. Hence the total cost of the nontrivial terms in
the integral is bounded by
$$
  (1+c)(1+O(1/u))R_n
     \left(\prod_{\ell>b^4}(1+c_\ell^2)-1\right)\ll b^{-2}R_n .
$$
This proves (7). The two remaining labels are coprime to each
other and to every spectator label. Repetitions inside the
spectator probability itself are allowed. The product can
contain powers of 2 and 5 on the second test side only.

## Large eigenvalues determined by the spectators

For each dyadic $N\ge1/2$ let $P_N=P\{N\le M<2N\}$.
Index a matrix by integers $N/2\le m\le4N$. On the given block
put $v_m(M,t)=\phi(m/M)e(t\sqrt m)$ and form
$$
   K_N=\int_{N\le M<2N}\overline v\,v^{\mathsf T}\,dP,
   \qquad z_m=\mathbf1_{m\ {\rm allowed\ in}\ g}\,r_2(m)m^{-3/4}.
$$
Thus $Y_n=\sum_N z^*K_N z$. The matrices are positive
semidefinite, $\operatorname{tr}K_N\ll N P_N$, and
$\|z\|_2^2\ll_\epsilon N^{-1/2+\epsilon}$ by the divisor bound.
Use an orthonormal eigenbasis $(e_{N,j})$ with eigenvalues
$\lambda_{N,j}$. Define
$$
    Y_n^*=\sum_N\ \sum_{\lambda_{N,j}>\sqrt N P_N}
                         \lambda_{N,j}|\langle z,e_{N,j}\rangle|^2 .
$$
Then $0\le Y_n-Y_n^*\le X^{o(1)}$ by the vector norm bound.
Only $O(\sqrt N)$ modes per block survive, by the trace.
Combined with (4) and (7), this proves the equivalent criteria
$$
 \boxed{\quad
    \text{Hardy}\quad\Longleftrightarrow\quad
       Y_n^*\le X^{o(1)}
       \quad\Longleftrightarrow\quad T_n\le X^{o(1)} .
 \quad}                                                             \tag{8}
$$
The convention $A_n\le X^{o(1)}$ means the upper bound
$O_\epsilon(X^\epsilon)$ at every positive $\epsilon$.
Only a one-sided upper bound on $T_n$ is required.

More precisely if the limsup in (4) equals $\sigma>0$, then for
each $0<\delta<2\sigma$ along a subsequence there is a block
and a mode with
$$
 \lambda_{N,j}>\sqrt N P_N X^{2\sigma-\delta},\qquad
 |\langle z,e_{N,j}\rangle|\ge N^{-1/2}X^{\sigma-o(1)}.              \tag{9}
$$
Indeed the lower modes contribute at most $X^{2\sigma-\delta+o(1)}$.
For the rest sum the trace bound over blocks using $\sum_N P_N=1$.
At most $O(\sqrt N X^{-2\sigma+\delta})$ modes qualify per
block. As a consequence it suffices to bound the projections on
the modes in (8) by $N^{-1/2}X^{o(1)}$ uniformly. A converse
to that last sufficient condition is not claimed.

The prime distinction is exact. With independent fair signs
attached multiplicatively to the complementary primes of $g$,
the expected quadratic form is at most
$O_\epsilon(P_N N^{-1/2+\epsilon})$ by squarefreeness and the
trace. The deterministic positive assignment need not enjoy this
orthogonality. As a hostile control, the abstract all-ones Gram
matrix on $N$ coordinates has trace $N$ and rank one. On the
flat vector of entries $N^{-3/4}$ it gives $\sqrt N$, whereas
the diagonal alone gives $N^{-1/2}$. This is a linear algebra
example, not an assertion about the actual spectator matrix.

## Deletions and a binary mask

In $T_n$, on the block $N\le M<2N$, one may delete any
$N^{3/2}X^{o(1)}$ ordered pairs. This remains true for
measurable choices made after inspecting the phases. Each
coefficient product is $O_\epsilon(N^{-3/2+\epsilon})$,
since the shifted labels carry the true disk coefficients.
Integrate against $P$ and use $\sum_N P_N=1$. The change is
at most $X^{o(1)}$. In particular one may delete all products
in any $O(N)$ intervals of length $O(\sqrt N)$ since each
product has $N^{o(1)}$ factorizations. Also one may remove
all pairs with $|\sqrt m-\sqrt n|=O(1)$ by direct counting.

At a putative positive exponent $\sigma$ on the subsequence of (9),
one may increase the deletion budget by $X^{2\sigma-\delta}$
with any fixed $0<\delta<2\sigma$ and still pay $o(Y_n)$.
For example remove every pair with
$|\sqrt m-\sqrt n|\le X^{2\sigma-\delta}$.
For each first label there are at most
$O(1+\sqrt N X^{2\sigma-\delta})$ choices of the second one,
by differentiating the square root on comparable labels. Thus a
positive exponent forces its own excess to survive on distant
frequencies, even if the exponent itself is very small.

There is a different way to thin the pairs. Pad the integer
index set to the next power of 2 and let $W$ be the corresponding
Walsh matrix, $W_{ij}=(-1)^{i\cdot j}$ in binary coordinates.
Integrate with weight $1+W_{ij}$ or $1-W_{ij}$ in place of 1.
This chooses a binary mask and doubles the retained entries.
First omit the gcd constraint. The change is at most
$O_\epsilon(N^\epsilon)$ pointwise by
$\|W\|_{\rm op}\ll\sqrt N$ and the two coefficient norms.
For the gcd constraint insert Möbius inversion again. On either
side, restricting the vector to multiples of $D$ gives
$\ell^2$ norm $O_\epsilon(N^{-1/4+\epsilon}D^{-1/2})$ by
counting multiples, uniformly for $D\le4N$. Thus summing the
Walsh error costs only one more logarithm. This proves (8) for
either masked version, with arbitrary simultaneous deletions as
above. The unpadded arithmetic subset need not split evenly.

## A wider deletion in the short-radius range

For $M\le t\le M^{209/200}$ the concurrent
[strip estimate (3)](../05-knowledge/results/cassidy_bias_20261231/STRIPS.md#divisor-factors-and-the-target-norm)
allows deleting one entire strip $|vm-wn|\le M^{19/32}$ from
the unmasked $T_n$, with arbitrary nonzero integer $v,w$.
The cost here is the absolute value **after** adding the terms.
This deletion can precede the arbitrary sparse deletions.

Indeed the Dirichlet norm there of a disk sum dilated by
$d$ with its $d^{-3/4}$ coefficient is
$O_\epsilon(M^\epsilon d^{-3/4})$ for every integer $d$.
Relate $g[D]$ to the disk by Euler convolution. For a
retained prime the ordinary multiplier is $1-3z^2+2z^3$,
and at a forced prime it is $2z(1-z)^2$. Outside the split
primes the infinite inert cost converges absolutely and the
prime 2 costs a constant. The excluded split primes have
multiplier $(1-z)^2$ and total absolute cost
$\exp(O(b+u^{35}/b))=X^{o(1)}$ by (1) and
$\sum_{j\le b^4}j^{-3/4}=O(b)$.
Thus the norm of each slot, also after (5), is bounded by
$X^{o(1)}8^{\omega(D)}D^{-3/4}$. This uses the strip input at
the original $M,t$, with the combined integer dilation inside
the sum. Integrating two slots against the Dirichlet kernel
selects the strip. Cauchy and Möbius inversion sum the costs
since $\sum_D 64^{\omega(D)}D^{-3/2}<\infty$. The resulting
pointwise bound integrates against $P$ unchanged, allowing the
strip choice to depend measurably on $M,t$. No extension of this
extra width beyond the stated time range is used.

**What remains.** The positive test vectors must be controlled
against a measure that is already concentrated by the other
$r-2$ factors. Ordinary unweighted time orthogonality cannot
replace this measure. [Finite controls](../04-computation/experiments/torus_hardy_shifts.txt)
check a two-site spectator model and the rank-one obstruction.
The [replay command](torus-hardy-divisor-shifts.md#checking-the-saving-and-transferring-it-to-the-growing-moment)
is shared with the divisor-shift estimate.
