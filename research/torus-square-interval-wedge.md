# Large prime divisors and the prime count between consecutive squares

**PROVED.** In either half of the interval between consecutive squares,
within each fixed reduced residue class modulo 24, more than 53.24%
of the entries eventually have a prime factor exceeding the lower
square root. Even restricting to composite entries whose complementary
factor exceeds $n^{1/5}$ leaves more than 8.53%. A fourth moment of
the same matrix recovers the prime count up to an explicit small
additive error. **OPEN.** A lower bound on that moment strong enough
to force one prime uniformly in $n$ would settle Legendre's conjecture.

The [parallel fourth-power trace](../05-knowledge/results/moore57_overlap_20261227/SQUARES.md#exact-prime-count-from-a-signed-fourth-power-trace) retains prime labels with their valuations in a single binomial coefficient. Here each half and residue class has its own operator, with reciprocal cofactors as singular values. For a prime larger than $2n$ the unique multiple $jq$ in the full interval, if present, gives the same label in both descriptions. Our extra coordinate is $j$ itself. The sieve below bounds how many rows any one $j$ can contribute.

## The two halves and the common triangular numbers

Use the [simplex and polygonal axes](../05-knowledge/results/catalan_moore_fibonacci_20261227/AXES.md).
For $n\ge2$ put
$$
 M=n^2+2n,\qquad C=n(n+1)=2T_n=2S_2(n)=2P_3(n).
$$
The endpoints of the open interval are $P_4(n)$ and $P_4(n+1)$.
Its primes are among $C\pm h$ for odd $1\le h<n$, since $C$ and
$M=n(n+2)$ are composite. At $n\equiv0,2\pmod3$ this has the form
$6Q\pm H$ with $Q=T_n/3$ and $H=h$. At $n\equiv1\pmod3$ the center
has remainder 2 modulo 6. This is one interpretation of the symmetric
pair, with an explicit choice of center.

The joint conditions $x\equiv 1\pmod8$ and $6\mid x-1$ select
$x\equiv1\pmod{24}$, exactly when $(x-1)/6$ is a multiple of four.
Similarly $x\equiv7\pmod8$ and $6\mid x+1$ select $x\equiv23\pmod{24}$
and $(x+1)/6$ a multiple of four. To retain every prime in the square
interval use **all eight** reduced classes modulo 24. The two special
classes alone miss both 5 and 7 at $n=2$.

## A wedge rank version of the binomial argument

Take an arithmetic progression $A=\{a+id:0\le i<L\}$ in either
open half $(n^2,C)$ or $(C,M)$ with $d>0$ and $\gcd(a,d)=1$.
Use the matrix
$$
 V_{m,q}=\frac qm [q\mid m],\qquad m\in A,\quad n<q\le M\text{ prime}.
$$
Each row contains at most one nonzero, since $(n+1)^2>M$. Each
column contains at most one, since a half has length $n$. Thus the
rank $r$ is the number of represented entries $m=jq$ with $q>n$,
and also the largest degree of a nonzero exterior power of $V$.
In the exterior product $\prod_{m\in A}(1+v_m\wedge f_m)$ with row
vectors $v_m$ and independent extra basis vectors $f_m$, the largest
number of simultaneously selected rows is $r$. Shared factors would
kill terms, and the $f_m$ keep distinct row choices separate.

For each $p\le n$ prime, set aside an entry with maximal valuation at
position $i_0$. If $p\nmid d$, every other valuation is at most
$v_p(i-i_0)$ by subtraction. If $p\mid d$ all valuations are zero.
Since $i_0!(L-1-i_0)!$ divides $(L-1)!$, we obtain for $L\ge1$
$$
 (n^2)^L < \prod_{m\in A} m
 \le (L-1)!\,M^{\pi(n)}\prod_{m=jq\in A,\ q>n}q
 \le (L-1)!\,M^{\pi(n)+r}.
$$
Here and below $q$ always denotes a prime. This is the factorial
cancellation in the binomial argument for Bertrand's postulate,
applied separately to each progression. To bound the discarded part,
$\prod_{k<p\le 2k}p\le\binom{2k}k\le4^k$. Summing at powers of two
gives $\sum_{p\le n}\log p=O(n)$, hence $\pi(n)=O(n/\log n)$ by
separating primes below $\sqrt n$. As $L\le n$, for $L\asymp n$,
$$
 \sum_{m=jq\in A,\ q>n}\frac{\log q}{\log n}\ \ge\ L-O(n/\log n).
 \tag{1}
$$
In particular $r\ge L/2-O(n/\log n)$. The projection to $q>M/2$
counts exactly the primes in $A$, since $n^2\ge M/2$. Its rank
depends on the small set of rows with $j=1$.

## A uniform bound by cofactor

Assume henceforth that $d$ is fixed and $L\asymp n$, as for a
full reduced class in one half. Write $N_j$ for the number of rows
$m=jq$ with prime $q>n$. It vanishes if $(j,d)>1$. For any fixed
$0<u<1$, uniformly for $j\le n^u$ coprime to $d$,
$$
 N_j\le(2+o(1))\frac{d}{\varphi(d)}\frac{L}{j\log(n/j)}. \tag{2}
$$

Here is a self-contained upper-bound sieve using a quadratic form. Candidates $q$
form a progression of step $d$ with at most $B=L/j+1$ terms.
Use squarefree $b\le z=\sqrt{n/j}/\log n$ coprime to $d$, including
1. For real weights $\lambda_1=1$, the sum of
$(\sum_{b\mid q}\lambda_b)^2$ over candidates majorizes $N_j$, as
primes greater than $n$ have only the term 1. Count by common
multiples first with the actual progression length. Since the main
quadratic form is nonnegative, replacing this length by $B$ gives
$$
 B\sum_{b,c}\frac{\lambda_b\lambda_c}{[b,c]}
     +\left(\sum_b|\lambda_b|\right)^2 .
$$
Here $[b,c]$ is the lcm. The quadratic form is
$\sum_r\varphi(r)Y_r^2$ with $Y_r=\sum_{r\mid b}\lambda_b/b$ by
expanding $\gcd(b,c)$. On this divisor-closed index set take
$$
 G=\sum_r 1/\varphi(r),\qquad Y_r=\mu(r)/(\varphi(r)G).
$$
Inversion gives $\lambda_1=1$, quadratic form $1/G$, and
$$
 |\lambda_b|=\frac{b}{\varphi(b)G}
      \sum_{s\le z/b,\ (s,bd)=1}\frac{\mu^2(s)}{\varphi(s)}\le1.
$$
Indeed all products of such squarefree $s$ with divisors of $b$
occur distinctly in $G$. Similarly multiplying by divisors of
$\operatorname{rad}(d)$ shows
$$
 \frac{d}{\varphi(d)}G\ge\sum_{r\le z}\frac{\mu^2(r)}{\varphi(r)}
 \ge\sum_{h\le z}\frac1h\ge\log z.
$$
The middle inequality groups by the product $r$ of the distinct prime
divisors of $h$. For fixed $r$ the unrestricted reciprocal sum is
$1/\varphi(r)$. The resulting $B/G+z^2$ proves (2).

Put $t_j=\log j/\log n$. For a nonnegative continuously differentiable
$F$ on $[0,u]$, (2) and partial summation give
$$
 \frac1L\sum_{j\le n^u} N_j F(t_j)
 \le 2\int_0^u\frac{F(t)}{1-t}\,dt+o(1). \tag{3}
$$
In fact $\sum_{j\le x,(j,d)=1}1/j=(\varphi(d)/d)\log x+O_d(1)$ by
inclusion-exclusion, which cancels the factor $d/\varphi(d)$.

Every represented row contributes $2-t_j+O(1/(n\log n))$ to (1).
Bound the contribution by $2-u$ plus the excess $(u-t_j)_+$.
Using (3) with $F=u-t$ gives
$$
 \frac rL \ge
 \frac{1-2u-2(1-u)\log(1-u)}{2-u}-o(1).
$$
Taking $u=0.23$ gives a constant above $0.53248$. For the rows with
$j>n^u$ alone, subtract the full contribution of the others with
$F=2-t$. This gives
$$
 \frac{\sum_{j>n^u}N_j}L
 \ge \frac{1-2u+2\log(1-u)}{2-u}-o(1).
$$
At $u=1/5$ the constant exceeds $0.08539$. Thus a positive rank
proportional to the interval length persists entirely among composites.

## How much of the fourth moment is prime?

Define $D_k=\sum_j N_j j^{-k}$, so $D_{4s}=\operatorname{tr}((VV^T)^{2s})$.
For $d=24$, apply (2) to $j\le\sqrt n$, then use $\sum N_j\le L$
in the tail. For fixed $k\ge4$, dominated convergence on the
majorant (bounded by a constant times $j^{-k-1}$ after scaling)
yields
$$
 0\le D_k-N_1\le
 \left(6\sum_{j\ge2,\ (j,24)=1}j^{-k-1}+o(1)\right)\frac L{\log n}.
$$
For $k=4$ the constant is below $0.00234$. Sum through 100 and bound
the remaining sum by $1/(4\cdot100^4)$ before multiplying by 6.
Consequently $D_4\ge0.00234 L/\log n$ would force a prime for large $n$.
A finite sufficient test is $625D_8>D_4$, since every complementary
factor $j>1$ here is at least 5.

There is a uniform exact recovery from a short list of fourth moments.
Let $b_1,b_2,\dots$ be the integers greater than one coprime to 24,
in order. Put
$$
 F_h(X)=X\prod_{i=1}^h\frac{b_i^4 X-1}{b_i^4-1},\qquad
 S_h=\sum_j N_j F_h(j^{-4}).
$$
This uses only $D_4,D_8,\ldots,D_{4h+4}$. The first $h$ possible
cofactors above one are killed and $F_h(1)=1$. All larger cofactors have the
same error sign, so
$$
 0\le(-1)^h(S_h-N_1)
 \le \frac{L}{b_{h+1}^4\prod_{i=1}^h(b_i^4-1)}.
$$
Stop once the denominator exceeds $2L$ and round to the nearest
integer. Since $b_i=3i+O(1)$, its log is $4h\log h+O(h)$, so
$(1+o(1))\log L/(4\log\log L)$ moments suffice. This is an exact
readout. The missing estimate is a lower bound on the cofactor-one
mass in at least one class in every interval. Equations (1)–(3)
control the combined mass and provide upper bounds on individual
cofactor contributions.

## Cosine in degrees as a smooth fourth-moment test

Interpret the degree version of the Dottie number as the fixed point
$d_*=\cos(\pi d_*/180)$, with scalar input in degrees. This differs
from converting an existing radian angle to degrees. The map is a
contraction of $[0,1]$ with constant at most $\pi/180$.
One obtains $0.99984774153108<d_*<0.99984774153110$.

Put $\theta=\pi d_*/180$ and $B=VV^T$. The normalized spectral sum
$$
 J_*=\frac{\operatorname{tr}(I-\cos(\theta B))}{1-d_*}
     =\frac{1}{1-d_*}\sum_{r\ge1}
       \frac{(-1)^{r+1}\theta^{2r}}{(2r)!}\,D_{4r}
$$
uses only multiples of four. An entry of cofactor one contributes
exactly one, a zero row contributes zero. For $0\le x\le1$, concavity
of sine on $[0,\theta/2]$ gives $\sin(x\theta/2)\ge x\sin(\theta/2)$.
The upper bound $\sin(x\theta/2)\le x\theta/2$ gives
$$
 D_4-N_1\le J_*-N_1\le
 \frac{\theta^2}{2(1-d_*)}(D_4-N_1)\le1.000026(D_4-N_1)
$$
with equality throughout if there is no composite contribution. For
the numerical constant use $1-\cos\theta\ge\theta^2/2-\theta^4/24$
and $\theta<\pi/180$. This supplies an analytic smoothing with essentially
the same cofactor error. The degree convention provides a normalization.
No prime existence estimate is gained from changing angular units.

## Reproduction

Run `python3 -B 04-computation/experiments/torus_square_interval_wedge.py` from the root.
See the [checker](../04-computation/experiments/torus_square_interval_wedge.py) and
[exact results](../04-computation/experiments/torus_square_interval_wedge.txt).
