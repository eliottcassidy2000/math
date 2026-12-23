# How often can a block still reach every finite answer?

**PROVED.** Take a transitive chain on $n$ sites and an apex beating
site $i$ when $w_i=1$. Fix $w_0=1,w_{n-1}=0$ for strength. Leave a
contiguous interval of $k$ interior sites fair and independent. Fix
every other bit arbitrarily. Probability here counts presentations.

Let $G$ be the gcd of $(j-1)!f_j$ over ordered covers of this block
by $j$ nonempty directed paths. By the
[exact residue theorem](chan-pak-independent-questions.md), $G=1$
means precisely that for every modulus every class with an odd
representative is attainable by a strong tournament keeping the
block intact. The enclosing tournament may depend on the class.

There is an absolute $C$ such that, uniformly for $k\ge C\log(n+2)$
and all fixed bits, as $n\to\infty$ the **set of primes dividing $G$**
converges in total variation to independent inclusions of odd primes with
probabilities $p^{-d_p}$, where $d_p=(p-1)/2$. In particular
$$
 \boxed{\Pr(G=1)\longrightarrow
   \prod_{p>2\ {\rm prime}}(1-p^{-d_p})
   =0.638130016177565655979723527403\ldots .}                    \tag{1}
$$

If one starts with a prescribed answer $H\equiv z\bmod m$ for the
block's own Hamilton count, with $m$ **fixed** and $z$ odd when $m$
is even, the conditional limit in (1) changes only at odd $p\mid m$.
Replace the corresponding factors by
$$
 \begin{cases}
  1 & p\nmid z,\\
  1-p^{1-d_p} & p\mid z .
 \end{cases}                                                    \tag{2}
$$
At 3 there is no further independent test after fixing $H\bmod3$.
At 5 there is one. At 7 there are two. Nothing here predicts the
probability that $H$ is prime.

## The fixed places

Write $P(t)$ for the count using $t$ ordered path slots, allowing
empty slots. By [§§1–3 of the profile proof](chan-pak-independent-questions.md),
for odd $p$,
$$
  p\mid G\quad\Longleftrightarrow\quad
  P(1)=\cdots=P(d_p)=0\bmod p .
$$
The coordinates at any fixed finite list of odd primes become jointly
uniform, even with fixed higher precision on $H=P(1)$. This proves the
finite projections of (1) and (2). Also $G\mid H$ is odd and
$G\mid n!(n+1)!$ from the singleton cover, so no $p>n+1$ can occur.

For clarity one can include a fixed dyadic answer in the same probability
argument. For modulus $2^u$ with $u\ge2$ use the coordinate
$(H-1)/2\bmod 2^{u-1}$. If a character sees an odd component, use the
same buffered long switches as in the profile proof, extending their
buffers to at least $u+2$. Each increment on the dyadic coordinate
is fixed within a type, as all exterior pair weights vanish there.
The nontrivial odd part of a phase ratio cannot be canceled by a root
of unity of order a power of two. If a character sees only the dyadic
coordinate, the [buffered adjacent switch](chan-pak-one-apex-all-modulus-buffered-bit-compiler.md)
increments it by one. In either case a fixed positive fraction of
windows in expectation supplies independent hidden switches with a
fixed nontrivial phase ratio. Averaging contracts exponentially in $k$.
The probability of the conditioning event thus tends to
$\gcd(2,m)/m>0$.

## Two slots suffice for the moving tail

**Uniform estimate.** For all sufficiently large primes $p$ and
$k\ge C_0\log p$,
$$
             \Pr(p\mid G)\le p^{-2}+O(e^{-ck})                  \tag{3}
$$
with absolute constants. The proof adapts the
[odd conductor](chan-pak-odd-conductor.md) and
[four-contact](chan-pak-two-apex-four-contact-lift.md) arguments.
We need a bound uniform in **every** direction of the two-slot plane.

Let $Y=P(2)/2^{n+1}$ in $\mathbb F_p$ and $e_p(t)=\exp(2\pi i t/p)$.
Take $(a,b)\ne(0,0)$ there. By the word formula (2) in the profile
proof, the coefficient of two distinct bits at distance $d\ge2$
in $aH+bY$ is
$$
 f(d)=-a2^{d-1}-\frac b4\big((3/2)^{d-1}+(1/2)^{d-1}\big).
$$
Freeze unused sites. Form disjoint groups, each with a left test of
$L+3$ bits, two spacer sites, a pivot interval $Z$ of $\ell$ bits,
two spacer sites and a right test of $L+3$ bits. Take
$L=\lceil\log_2 p\rceil+3$ and $\ell=\lfloor(\log_3 p)/2\rfloor$.
There are $\gg k/\log p$ groups when $C_0$ is large enough.

Apply Cauchy–Schwarz to the average over test bits of the conditional
expectation over pivots. Use two independent copies of all pivots with
differences $\Delta_j$. Pure test terms cancel and each test bit now
averages separately. Thus
$$
 |\mathbb E e_p(aH+bY)|^2\le
 \mathbb E_\Delta \prod_{i\ {\rm test}}|\cos(\pi v_i/p)|,\qquad
 v_i=\sum_{j\ {\rm pivot}}\Delta_j f(|i-j|).
$$

**Remove all other exponentials.** On either test the possible bases
are $2,1/2,3/2,2/3$. Choose $r=3/2$ if $b\ne0$ and $r=2$ otherwise.
For the forward shift $S$ take
$$
 Q(S)=\prod_{s\ne r}(\operatorname{den}(s) S-\operatorname{num}(s))
$$
over the other three bases in lowest terms. For $p\ge7$ these four
bases are distinct. On the first $L$ sites of each test,
$Q(S)v_i=W_\pm r^i$, using absolute indices. The amplitudes satisfy
$$
 W_+-W_-=Q(r)c_r\sum_{j\in Z}\Delta_j r^{-j},\qquad
 c_{3/2}=-b/6,\quad c_2=-a/2 .                                 \tag{4}
$$
Indeed every external pivot stays on the same side. The chosen base
from a local pivot occurs only on the right test. For $r=2$ it matters
here that $b=0$.

Each jump has maximum atom at most $2^{-\ell}$. Fix the second pivot
copy and write $r=u/v$ in lowest terms. After shifting the origin and
clearing denominators, a collision would give a multiple of $p$ of
the form $\sum_{h=0}^{\ell-1} e_h u^{\ell-1-h}v^h$ with
$e_h\in\{0,1,-1\}$. Its absolute value is at most $3^\ell<p$.
Reduction modulo $u$ and stripping the last digit force all differences
to vanish.

**Count low energy amplitudes.** On either test consider the $W$ with
$$
 \sum_{i\ {\rm first}\ L}\|Wr^i/p\|^2<\epsilon L ,
$$
where the norm denotes distance to the nearest integer. Take centered
representatives $x_i$ of $Wr^i$. The carries
$(ux_i-vx_{i+1})/p$ are integers of absolute value at most two.
A nonzero carry needs an endpoint of size at least $p/5$. At most
$50\epsilon L$ carries can be nonzero. The list determines $W$.
Indeed the final difference of two lifts of the same list is a multiple
of $u^{L-1}>p$ and has absolute value less than $p$. Consequently the
number of such amplitudes is at most
$$
 \sum_{j\le50\epsilon L}\binom{L-1}{j}4^j .
$$
By the binomial bound this is at most $p^\eta$ for any prescribed
$\eta>0$ by first choosing $\epsilon$ sufficiently small and then
$p$ sufficiently large.

For both tests to have low energy the jump must lie in a fixed
difference set of size at most $p^{2\eta}$. Choose
$2\eta<\log 2/(2\log 3)$. By (4) membership has probability at most
$p^{-c_1}$, independently across groups. Independence is needed only
for **these enlarged events**, since the amplitudes themselves depend
on other groups. Otherwise at least one test has unfiltered energy
at least $\epsilon L/\|Q\|_1^2$ by the triangle inequality in the
Euclidean norm, with $\|Q\|_1$ the sum of absolute coefficients.
Using $|\cos(\pi x)|\le e^{-2\|x\|^2}$ gives a factor at most
$p^{-c_2}$ there. Bounding each exceptional group by one and averaging
the product gives at most $(p^{-c_1}+p^{-c_2})^{\#\mathrm{groups}}$.
Taking square roots proves exponential decay in $k$. Fourier inversion
at $(H,Y)=(0,0)$ proves (3).

For $R$ sufficiently large the probability of any prime divisor above
$R$ is now at most $\sum_{j>R}j^{-2}+O(n e^{-ck})$. Choose $C$ so the
last term tends to zero. Conditioning costs at most a fixed factor.
The independent limit has vanishing tail too. Truncating to the finite
set up to $R$ proves total variation convergence and both products.

## Choosing the real size first

For every fixed $m,z$ as above with $3\nmid\gcd(m,z)$ and every
sufficiently large real $X$, there is a **strong** one-apex block with
$$
 H\equiv z\bmod m,\qquad G=1,\qquad
 |H-X|=O\big(\sqrt X(\log X)^{C'}\big)
$$
for an absolute $C'$. Choose $n$ of fixed parity with
$2^{n-2}\le X\le2^n$. Set $k=C\log(n+2)+O(1)$ rounding up to the
same parity, $s=(n-k)/2$. The two sums
$$
 U=\sum_{i<s} w_i2^{-i},\qquad V=\sum_{i<s}(1-w_{n-1-i})2^{-i}
$$
over $0\le i<s$ independently approximate every point in $[1,2]$
within $2^{1-s}$. Aim both at $\sqrt{X/2^{n-2}}$. The inversion
formula gives $H=2^{n-2}(UV+O(2^{-s}))+O(n)$ uniformly in the
middle, by summing the two geometric tails and the adjacent terms.
The conditional product is positive, so some middle works. When
$3\mid\gcd(m,z)$ the obstruction to $G=1$ is exact.

**OPEN.** This retains the ability to extend the block to arbitrary
future finite answers. The [smaller three-tenths window](chan-pak-two-root-window.md)
has different constraints. Neither result sets the final integer
quotient to zero. Counting words loses the multiplicity of heights.

## Reproduction

    python3 -B 04-computation/experiments/chan_pak_universal_content_density.py

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_universal_content_density.py)
bounds the product by rational arithmetic through 47 with a geometric
tail starting at 49. It checks both filters and carry uniqueness for primes
7 through 101, and counts all strong endpoint words at lengths 2 through
16, including 9,967 successes among 16,384 words at length 16. Through
length 8 it compares prime support to the cover gcd from subset counting.
