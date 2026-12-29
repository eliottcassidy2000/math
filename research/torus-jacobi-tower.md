# Recovering a Jacobi triple rule from twelve decimal places

**CONDITIONAL identification, PROVED formula, FINITE-EXACT inverse test.**
For odd $n\ge5$ let $r_n$ denote a nonnegative integer. Consider
$$
 R(x)=\sin x+4\sum_{n\ge5\text{ odd}} r_n\frac{x^{n-2}}{(n-2)!},
 \qquad \rho=e^{-\pi}R(\pi).
$$
The digits $0.996939139550\ldots$ and the name “Jacobi symbol” leave
the triple predicate unspecified. There is nevertheless **exactly one**
nonnegative integer rule depending only on $n\bmod12$ compatible with
those digits, either truncated or rounded. It is
$$
 r_n=[n\bmod12\in\{3,5,9\}]
 =\left[\left(\frac{3}{n}\right)\ne1\right]
  \left[\left(\frac{-3}{n}\right)\ne1\right].
$$
If the digits are a prefix, this is also the unique **binary** rule
depending only on $n\bmod24$. This second family encompasses every
binary function of the Jacobi symbols with nonzero numerators of the
form $\pm2^a3^b$ for nonnegative $a,b$.

The [two angular normalizations](torus-cassidy-constant.md)
give the same initial run through 2000 and provably different
return sets. The [Hardy grid](torus-hardy-grid.md) uses both
returns to sample the circle, divisor and zeta discrepancies.

## Two signs and three vertices after a root

Take the [two-switch board](../05-knowledge/results/chanpak_reciprocity_pentagon_gate_20261205/README.md).
Orient $0,1,2,3$ in increasing order, reversing $02$ and $13$ according
to the two displayed bits $a,b$. Count the ordered triples of distinct
remaining vertices $(i,j,k)$ giving $0\to i\to j\to k\to0$.
A cycle forces $k=2$ and $a=1$. Then $j=1$, $i=3$ and $b=1$.
Thus the ordered triple count is $ab=r_n$. Directly the ordinary
Hamilton path counts for the four switch settings are $1,3,3,5$,
or $1+2a+2b$. Taking the rooted cycle retains a genuine mixed term.

At multiples of three both Jacobi symbols are zero and both switches
are on. On classes $1,5,7,11$ modulo 12 the symbol pairs are respectively
$(+,+),(-,-),(-,+),(+,-)$. To see the rule for 3 at primes $p>3$,
fold $3j$ to its representative in $[-(p-1)/2,(p-1)/2]$ for
$1\le j\le(p-1)/2$. The absolute values permute the indices. Multiplying
and canceling the factorial gives the sign
$(-1)^{\lfloor p/3\rfloor-\lfloor p/6\rfloor}$ since precisely
$p/6<j<p/3$ fold negatively. This equals the quadratic character by
Euler's criterion. The same folding for 2 gives
$(-1)^{(p-1)/2-\lfloor p/4\rfloor}$ at odd primes. Together with
$(-1/p)=(-1)^{(p-1)/2}$ these sign tables multiply under products of
odd denominators, proving the period statements for composite
denominators as well.

## The exact expression

Write $k=n-2$. The allowed exponents are $k\equiv1\pmod6$ or
$k\equiv3\pmod{12}$, omitting $k=1$. For
$E_{m,j}(x)=\sum_{k\ge0,\ k\equiv j\bmod m} x^k/k!$ the finite
geometric sum gives
$$
 E_{m,j}(x)=\frac1m\sum_{\omega^m=1}\omega^{-j}\exp(\omega x).
$$
Pairing opposite and conjugate roots in
$R(x)=\sin x+4(E_{6,1}(x)+E_{12,3}(x)-x)$ gives
$$
 R(x)=\tfrac13\sin x+2\sinh x
 +\tfrac4{\sqrt3}\cosh(x/2)\sin(\sqrt3 x/2)
 +\tfrac43\cosh(\sqrt3 x/2)\sin(x/2)-4x .
$$
Consequently
$$
 \rho=1-e^{-2\pi}
 +4e^{-\pi}\left(
 \frac{\cosh(\pi/2)\sin(\sqrt3\pi/2)}{\sqrt3}
 +\frac{\cosh(\sqrt3\pi/2)}3-\pi\right)
 =0.9969391395500146683718448513659596639699\ldots .
$$
Restoring $n=3$ adds $4\pi e^{-\pi}$, giving
$1.53998125215120143939\ldots$. Equivalently, the original value is
four times the probability that a Poisson variable of mean $\pi$
lands in these classes with the first exponent removed. The
[earlier factorial reading](heraclitus_pi_factorial_mrb_poisson_tail_and_level_five_20261215.md)
uses $\pi^{n/2}R^n/(n-2)!$. It gives exactly this Poisson
law on taking its radius $R=\sqrt{\pi}$ and dividing the unnormalized
weights by $\pi^2$. The successive ratio for $\pi^{n-2}/(n-2)!$ is
$\pi/(n-1)$, so the peak is uniquely $n=5$. On the full odd tower the
two lowest exponent slots would be 1 and 3. The cutoff suppresses the
first of them.

## How much do the digits force?

Put $w_n=4e^{-\pi}\pi^{n-2}/(n-2)!$. Consecutive odd terms have
ratio $\pi^2/(n(n-1))<1/2$ for $n\ge5$. Each term exceeds the
sum of the later ones. For a binary rule, keep a prefix if its sum,
augmented by any amount between zero and the remaining total weight,
meets the specified decimal interval. For truncation this leaves
exactly the indices $5,9,15,17,21,27$ through 27. For rounding,
the last index may also be absent. In each case every binary
continuation beyond 27 fits. The twelve indices tested are a complete
set of odd classes modulo 24.

For arbitrary nonnegative **integer** counts of period 12, group the
weights by first index $5,7,9,11,13,15$. Denote the six sums by
$W_i$ and an outward enclosure of each by $[l_i,u_i]$. Use the
closed interval $[A,B]=[0.9969391395495,0.996939139551]$ covering
both decimal conventions. Positivity alone bounds the six counts
by $1,2,9,70,782,12368$, respectively. Given a partial enclosure
$[s,t]$, enumerate the next count from 0 through $\lfloor(B-s)/l_i\rfloor$,
adding its scaled interval. At the last coordinate also require
a count at least $\lceil(A-t)/u_i\rceil$. The only surviving tuple
is $(1,0,1,0,0,1)$. The direct evaluation above verifies its inclusion.

The checker uses rational enclosures throughout. It bounds $\pi$
by the alternating arctangent series in
$16\arctan(1/5)-4\arctan(1/239)$, an identity obtained by the
tangent addition law. It bounds $e^\pi$ through order 85 with a
geometric tail starting at order 86. It then encloses $w_n$ through
$n=71$ on a grid of step $10^{-42}$. The whole remaining odd tail
is below one grid step, by bounding the ratios from $n=73$ onward.

**Why the definition still matters.** Multiply the first switch by
$(29/n)^2$, using Jacobi notation. The resulting triple rule
$r'_n=r_n[29\nmid n]$ still has $r'_3=1$. It first changes at
$n=29$ and gives $0.996939139550014247889844835927\ldots$.
Both rules fit all twelve supplied decimals. The exact evaluation
therefore identifies the period-12 model, leaving the intended
unrestricted rule dependent on its actual choice of triples.

Reproduce the [certified enclosures](../04-computation/experiments/torus_jacobi_tower.txt)
from the repository root with
`python3 -B 04-computation/experiments/torus_jacobi_tower.py`.
