# Prime factors that distinguish the remaining shell labels

**PROVED reduction for the actual disk.** In the
[order-160 mixed moment](../05-knowledge/results/cassidy_same_shells_20261229/SQUARES.md),
a more restricted list of tuples suffices than the square-independent
ones. For every nonempty subset of the labels there must be a label
with a large product of primes that appear exactly once in it and
nowhere else in that subset. These primes can all be required to
split in the Gaussian integers. At the original exceptional roots
the analogous restriction works simultaneously with the
[exact Gaussian sieve](torus-hardy-euler.md) and the deletion of
dilation contacts. This preserves each untrimmed moment growth
exponent in the stated ranges. The signed upper bound on the surviving
tuples remains **OPEN**.

## The local-to-global idea

The [comparison configuration](https://github.com/constantterm/gln/blob/main/comparator.json#L2-L10)
of constantterm/gln distinguishes the challenge declarations from
[the solution entry point](https://github.com/constantterm/gln/blob/main/Results/Main.lean#L127-L137).
We have not checked its Lean dependency closure. We use an idea
visible in its [tensor parameter calculation](https://github.com/constantterm/gln/blob/main/Results/Clauses/LFunctions/RankinSelberg/RiemannHypothesis.lean#L219-L245).
Keep the individual local factors and their multiplicities until
after taking the ordered product. We need no conjecture or external
theorem from that project.

For the disk, $a(n)=r_2(n)/4$ has local series
$(1-z)^{-1}(1-\chi z)^{-1}$ with $\chi=\chi_{-4}(p)$ at $p$.
Its two parameters are $1,\chi$. Squaring the **coefficients**
gives a correction to the four ordered tensor parameters
$1,\chi,\chi,\chi^2$,
$$
 \sum_{j\ge0}a(p^j)^2 z^j
       =\frac{1-\chi^2z^2}
              {(1-z)(1-\chi z)^2(1-\chi^2z)} .
$$
This follows by taking $\chi=0,1,-1$ in turn. Thus with
$Z(s)=\zeta(s)L(s,\chi_{-4})$,
$$
   \sum_{n\ge1}\frac{a(n)^2}{n^s}
        =\frac{Z(s)^2}{(1+2^{-s})\zeta(2s)}\qquad(\Re s>1).
$$
This only handles equal labels. To retain the unequal ones we
record the **incidence of each prime across slots**. A split prime
appearing to exponent one at a single slot supplies a distinguished
coordinate for it. The next estimate controls the cost of having too
few such coordinates, including high prime powers.

## The restriction

Let $p$ be a fixed number of slots. A label $n_i$ is a positive
integer, and the ambient scale is $R$. Ignore a chosen set $E$
of $O_p(\log R)$ primes, which can include all primes through
$\log R$ and the primes dividing the fixed dilations. Keep it
fixed for each sum. For a nonempty index set $J$ put
$$
 P_i(J)=\prod_{\substack{\ell\ {\rm prime},\ \ell\notin E\\
                   v_\ell(n_i)=1,\ \ell\nmid n_j\ (j\in J\setminus\{i\})}}
                   \ell,\qquad i\in J .
$$
Give each slot a threshold $L_i\ge1$. The required condition is
$$
      \boxed{\forall\,\varnothing\ne J\subseteq\{1,\ldots,p\},
                  \quad\exists i\in J:\ P_i(J)>L_i.}                  \tag{1}
$$
Equivalently, repeatedly remove a slot satisfying the test on
the remaining set until no slots remain. Indeed the product
only increases for other slots after a removal. Conversely the
first removed member of each subset witnesses (1).

With $2\in E$, every prime in these products is $1\bmod 4$ on
represented labels, since inert primes have even valuation. Choosing
one prime at each removal gives a triangular minor with diagonal
ones in the matrix of prime valuations. It has determinant one
over the integers. This implies independence over every finite
field. The inverse direction fails even at the smallest thresholds.
For instance at $E=\{2\}$ the represented labels $125,13$ have
independent square classes but $125=5^3$ has no such prime.
Even the one label $5^2 13^3$ has a primitive valuation vector
and no exponent one. An example with three labels in one dyadic band
is $(1040,1768,1105)$. On the primes $5,13,17$ the valuation matrix is
$$
                \begin{pmatrix}1&1&0\\0&1&1\\1&1&1\end{pmatrix}.
$$
It has determinant one, yet no prime outside $\{2\}$ occurs in just
one label. The first removal is impossible even for $L_i=1$.

## An interval estimate for the prime powers left behind

We give the counting detail because treating every squarefull
integer as a square would invalidate the argument. An integer is
squarefull when every prime dividing it occurs at least twice,
including 1 by convention. Let $I$ be an interval of length at
most $H$ in $[cX,CX]$ for fixed $0<c<C$ and $X\ge1$, with
$1\le H\ll\sqrt X$. For positive integers $s$ put
$$
            F(s)=\#\{w\text{ squarefull}:sw\in I\}.
$$
Then for any $\epsilon>0$
$$
    \boxed{\|F\|_{\ell^2(s)}\ll_\epsilon
                X^\epsilon(\sqrt H+X^{1/6}).}                       \tag{2}
$$

Write $w=b^2 d^3$ by putting each odd exponent into the squarefree
$d$ once and taking the remaining square. We may drop squarefreeness
for an upper bound. For a fixed $d$, each $s$ permits $O(1)$
integers $b$, by the spacing of $s b^2 d^3$. There are
$O(1+H/d^3)$ possible integers $s b^2$, each with subpower
multiplicity. The triangle inequality over $d\le X^{1/6}$ now
costs $O_\epsilon(X^\epsilon(\sqrt H+X^{1/6}))$.

For $d>X^{1/6}$ take dyadic bands $d\asymp D$, $s\asymp S$,
$b\asymp B$ with $S B^2 D^3\asymp X$. Let $N_s$ be the number
of pairs on a band. The total $\sum_s N_s\ll X^{o(1)}D$
by the fixed-$d$ bound. For each $s,b$ the number of $d$ is
bounded, since the available length is $O(DH/X)=O(1)$.
Thus $N_s\ll B$. For $D>X^{1/4}$ we already have
$\sum N_s^2\ll S B^2\ll X/D^3\ll X^{1/4}$.

For $X^{1/6}\ll D\le X^{1/4}$ we also have
$$
                        N_s\ll (BD)^{1/3}.
$$
For fixed $s$ the points lie within $O(B/\sqrt X)$ vertically
of $f(d)=\sqrt{y/s}\,d^{-3/2}$ for a fixed $y\in I$.
Here $f''\asymp B/D^2$. Split into intervals of length
$\lambda=c_0(D^2/B)^{1/3}$ for small fixed $c_0$.
Twice the area of a triangle in one interval is
$O(B\lambda^3/D^2+\lambda B/\sqrt X)<1$, by subtracting
the tangent line. Indeed $BD\ll\sqrt{X/D}$. Integral points
in that interval are therefore collinear. A vertical line
contains $O(1)$ possibilities. For any other line the portion
within the vertical tolerance of the convex graph consists of
at most two intervals, each of length $O(D X^{-1/4})=O(1)$.
This follows from the lower bound on $f''$ by comparing the
midpoint of each interval to its endpoints. Thus each interval
of length $\lambda$ costs $O(1)$ points, as asserted.

Three bounds now finish the proof, up to subpower factors.

* For $S\le\sqrt D$ use
  $\sum N_s^2\ll S(BD)^{2/3}\ll X^{1/3}(S^2/D)^{1/3}$.
* For $S>\sqrt D$ and $D\le X^{2/9}$ use
  $\sum N_s^2\ll X^{o(1)} D(BD)^{1/3}\ll X^{1/6+o(1)}D^{3/4}$.
* For $S>\sqrt D$ and $D>X^{2/9}$ use
  $\sum N_s^2\ll X^{o(1)}DB\ll X^{1/2+o(1)}D^{-3/4}$.

Each gives $X^{1/3+o(1)}$. Sum the norms over logarithmically many
bands. This proves (2).


## The price of a failed test

Consider a group of slots that fail (1) together. Other labels
may already be fixed. Include their prime factors in $E$ when
estimating the new slots, which only decreases $P_i$. All integers
in the proof are at most $R^{O_p(1)}$. An integer of this size
supported on a prescribed $O_p(\log R)$ primes has $R^{o(1)}$
possibilities. For any fixed $\epsilon>0$, multiply its size bound
to power $\epsilon$ by
$\prod_{\ell\in E}(1-\ell^{-\epsilon})^{-1}$. The logarithm of the
product is $o(\log R)$ by comparison with the first $O_p(\log R)$
integers. Let $\epsilon$ decrease.

For each new slot write its label as
$$
                        n=h u s w.
$$
Here $h$ takes the primes in $E$ with their full powers, $u\le L$
is the product of private primes of exponent one, $s$ takes all
prime powers shared with other new slots outside $E$, and $w$ is
squarefull. At a slot in a failing subset, every exponent-one
prime outside $E$ occurring only in this new slot counts toward
$u$. Primes occurring only in old slots do not cause difficulty.
If the input is a label times a fixed dilation, put the primes of
that dilation in $E$ and use the undilated label in this factorization.

Sum the absolute weights in one slot for a fixed $\operatorname{rad}(s)$
and regard the result as a vector indexed by that radical.
Cauchy–Schwarz to pass from $s$ to $\operatorname{rad}(s)$
costs $R^{o(1)}$ in its $\ell^2$ norm by the support observation.
We can overcount by dropping coprimalities **after** retaining the
shared radical. The following three bounds are for those norms,
up to $R^{o(1)}$.

* **Spectral.** For $n\asymp M$ with weights $\ll R^{o(1)}M^{-3/4}$,
  the bound is $M^{-1/4}\sqrt L$. Indeed there are
  $O(\sqrt X)$ squarefull integers through $X$, by summing
  $\sqrt{X/d^3}$. Sum $\sqrt{M/(hus)}$ over $u\le L$,
  then take the square norm in $s$.
* **Physical.** For $n\asymp r^2$ in an interval of width
  $H\ll r$ with weights $\ll R^{o(1)}r^{-1/2}$ the bound is
  $$
               (H/r)^{1/2}\sqrt L + r^{-1/6}L^{5/6}
                                    \qquad(1\le H\ll r).             \tag{3}
  $$
  For fixed $h,u$ apply (2) with scale $\max(1,r^2/(hu))$ and width
  $\max(1,H/(hu))$. Only $hu\ll r^2$ matters, so the added 1
  is absorbed in the $X^{1/6}$ term with a constant. Sum over
  $u\le L$ and the subpower choices of $h$. A bounded number
  of intervals is allowed, as are rapidly decaying tails
  by summing translates with the decay. For $H<1$ one can
  just use $O(1)$ labels.
* **Physical band.** For the [radial Poisson weights](../05-knowledge/results/cassidy_same_shells_20261229/SQUARES.md#two-descriptions-one-expansion)
  with $r\asymp R$, $H\asymp R/\sqrt M$, this gives
  $M^{-1/4}\sqrt L + R^{-1/6}L^{5/6}$. The decay in that estimate
  allows summing intervals of this width, including the tail.

The absolute sum over the jointly failing slots is bounded by the
**product** of the respective bounds. To see this, group the
shared primes according to their exact incidence subset $A$ of
new slots. Put $v_A$ equal to the product in each group, taking
one for the empty product. At each slot the radical is
$\prod_{A\ni i}v_A$. Each variable $v_A$ occurs in at least two
slots. Dropping restrictions between the variables only increases
the sum of nonnegative majorants. In one variable apply Hölder
with exponent $|A|$ to each of the incident functions and bound
each resulting counting norm by its $\ell^2$ norm. Iterate over
the variables. Each radical has at most $R^{o(1)}$ factorizations
at one slot since there are boundedly many incident subsets and
the divisor bound applies. This proves the product estimate even
for primes occurring at three or more slots. When there is no
shared prime use the entry at radical 1.

## The order-160 improvement

Take the [mixed expansion and weighted integral](../05-knowledge/results/cassidy_same_shells_20261229/SQUARES.md)
of order $p=2q\ge4$, dyadic $M\le R$. Retain only (1) with
$$
  L_{\rm spectral}=M^{1/2-1/p},\qquad
  L_{\rm physical}=\min\{M^{1/2-1/p}, R^{1/5} M^{-3/(5p)}\}.          \tag{4}
$$
Keep also the earlier within-list forbidden graphs of maximum
degree $O(M^{1/2-1/p})$ if desired. For $p=160$ the spectral
threshold is $M^{79/160}$ and the physical one is at least
$M^{157/800}$. For the purely spectral expansion all slots have
the first threshold. Across the two signs of that expansion the
same graph deletions are allowed.

The [prior error estimate (2)](../05-knowledge/results/cassidy_same_shells_20261229/SQUARES.md#two-descriptions-one-expansion)
holds unchanged for the new retained signed sum. Indeed each
slot of a failing subset costs at most $R^{o(1)}M^{-1/(2p)}$
by (3)–(4). For an intersection of several failures expose the
subsets in any order. Conditional on the earlier labels, bound
each new group by the product estimate, summing last groups first.
Events with no new slot cost at most one. For any additional graph
restrictions attach all positions connected to existing slots and
start disconnected components with an edge. The first edge costs
$O(R^{o(1)}M^{-1/p})$ by summing one weight absolutely and using
degree times maximum weight for the other. Indeed the respective
total weights are $O(R^{o(1)}M^{1/4})$ and
$O(R^{1/2+o(1)}M^{-1/2})$. Each subsequently attached position costs
$O(R^{o(1)}M^{-1/p})$ or less by the same degree bound.

Consequently inclusion-exclusion, leaving uninvolved slots signed,
bounds the pointwise difference from $|S_M(t)|^p$ by
$$
       R^{o(1)} \sum_{j=1}^p M^{-j/(2p)} |S_M(t)|^{p-j}+O_A(R^{-A})
$$
using the physical Poisson estimate for the unrestricted product.
Here $S_M(t)$ is the smooth spectral sum from the cited expansion.
For the purely spectral version use $M^{o(1)}$ and omit the last
error, uniformly in all real $t$, if $E$ contains $O_p(\log(2M))$
primes. Apply Hölder on the weighted bands as in the cited proof.
Thus the **same** fixed budget $R^{1+2\delta}$ is equivalent to the
upper bound for the retained signed sum, with $\delta=1-\rho$.
The error is negligible relative to that budget at the target.
No step sums all the slots absolutely once an uninvolved slot
remains.

## The same restriction at an individual exceptional root

Use the notation and conclusions (1) and (2) of the
[exact Euler inversion](torus-hardy-euler.md#the-two-tests),
including either $(k,d)=(2,2)$ or $(4,1)$. Thus there are $k$
Gaussian points, no common Gaussian prime to exponent $d$, and
possibly a forbidden graph of degree at most
$r^{o(1)}U^{2-\kappa}$ on norm labels, where
$$
                r=\sqrt x,\qquad U=1+|Y(x)|,\quad 0<\kappa<2 .
$$
Now additionally impose (1) at every such shell reading with
$L_i=U^{2-\kappa}$ and, for example, $E$ the primes through
$\max(7,\log r)$. The exponent and count conclusions still hold
for this stricter reading. In particular a power failure forces
positive signed excess among **fully primitive Gaussian quartets
with a unit triangular prime minor** at a fixed smaller shared
scale attached to many exceptional roots. The same conclusion
with pairs uses a squarefree common Gaussian divisor.

Here are details of the simultaneous restrictions. In a Möbius
term indexed by an ideal of norm $b$, set
$u=r/b^{d/2}$. The undilated shell labels are near $q u^2$ in
intervals of length $O(u^2/r)$, with $q$ among the four fixed
dilations. Each slot normalized by $u^{-1/2}$ has absolute weight
$\ll r^{o(1)}u^{-1/2}$. Include the primes dividing $b$ in the
ignored set when bounding a failure. This only relaxes the failure
condition. In these normalizations the Möbius term has prefactor
$1/b$ as in the Euler proof.

If $u\le r^{2/3}$ the total absolute weight of each slot is
$\ll r^{o(1)}$ since $(1+u^2/r)/\sqrt u=O(1)$ and nonempty shells
have $u\gg1$. Otherwise (3) bounds the cost per failing slot by
$$
 r^{o(1)}\Big(U^{1-\kappa/2}
                  +u^{-1/6}U^{5/3-5\kappa/6}\Big)
                   \ll r^{o(1)}U^{1-\kappa/2}.                     \tag{5}
$$
Here the elementary truncated disk formula gives
$U\ll r^{1/6+o(1)}$ by cutting off at $r^{2/3}$,
so $u^{-1/6} U^{2/3}\ll r^{o(1)}$. This is where the exponent
$1/6$ in (2) pays for the full range $2-\kappa$.

The graph pulled back along the map $n\mapsto b^d n$ still has
degree $\Delta\le r^{o(1)}U^{2-\kappa}$. A first edge costs at
most $r^{o(1)}\Delta$ since the total normalized mass at a slot
is $\ll r^{o(1)}\sqrt u$ for $u\gg1$ and a single label costs
$\ll r^{o(1)}u^{-1/2}$. Attaching another vertex costs at most
$r^{o(1)}\min(\sqrt u,\Delta/\sqrt u)\le r^{o(1)}\sqrt\Delta$.
All estimates also hold when $u$ lies in the bounded range of
nonempty shells. Thus with $j\ge1$ involved positions the
normalized error per ideal, including the harmonic factor, is
$$
       \ll r^{o(1)} b^{-1}
             U^{j(1-\kappa/2)}|T_b(x)|^{k-j},
$$
where untouched positions retain the signed $T_b$ of
[the Euler proof](torus-hardy-euler.md#why-the-order-drops-from-six-to-four).
Apply Hölder in $L^{p/k}$ for $p\ge k$ and use (4)–(5) there.
On the power record blocks the error for each fixed outer
ancestor is $O(R^{o(1)} A_J^{k-\kappa/2})=o(A_J^k)$, since
the harmonic sum is subpower. The global upper exponent also
persists by the same estimate with $R^{\alpha+o(1)}$ in place
of $A_J$. Thus (6)–(7) there apply and prove the asserted
conclusions.

## The precise contribution of twists

Condition (1) allows independent phases on those labels. Choose
the primes of the triangular minor. Given arbitrary target phases
on the $p$ labels, solve the triangular system on $\mathbb R/\mathbb Z$
for the phases at these primes and take phase zero at the others.
The resulting completely multiplicative twist is identically one
on the ignored primes. The same construction works in every finite
cyclic group. These twists depend on the tuple. They need not be
global Hecke characters.

For a single random completely multiplicative sign, take independent
fair signs at all primes outside the ignored set. In an expansion
of any fixed even absolute moment, the average of every tuple
satisfying (1) is zero already by its first distinguishing prime.
The following rigorous stronger statement explains both the gain
and its limit. Fix any finite ignored set, keeping those signs one.
Then almost surely
$$
    \sup_{R\le r\le2R}
      \left|r^{-1/2}\sum_n a_{r^2,r}(n)r_2(n)\,\xi(n)\right|
          \ll_{\xi,\epsilon} R^\epsilon
          \qquad\text{for every }\epsilon>0,                         \tag{6}
$$
with $a$ the [physical four-band weight](torus-hardy-primitive.md#a-compact-shell-observable).
This is a statement about the compact shell observable under prime
signs. It does not assert an analogous identity with a twisted
disk discrepancy.

Indeed a nonzero expected term requires even total exponent
at every unignored prime. In particular the **whole** list
fails the private-prime test with $L=1$. Apply (3) and the
product estimate directly to that list with $H\asymp R$.
All fixed even moments are $R^{o(1)}$ uniformly at each radius.
To get a simultaneous statement use a mesh $r^2\in\mathbb Z$
on the dyadic block. Moving by one in squared radius crosses
$O(1)$ central jumps per dilation, each costing $R^{-1/2+o(1)}$
in normalized units. All other weight changes have size $O(1/R)$
per shell before normalization, by the linear pieces of $W$ and
the change of width. There are $O(R)$ such shells. The total
variation over that one step is $O(R^{-1/2+o(1)})$. Markov with
a fixed even order exceeding $4/\epsilon$, the union bound over
$O(R^2)$ sites and summation over dyadic $R$ prove (6), taking
a countable sequence of losses decreasing to zero.

This argument cannot set all signs to one in (6). The all-one
choice has probability zero, and the surviving products generally
do contribute there. The missing deterministic estimate is a
bound on precisely that signed contribution for the actual
unmodified arithmetic weights.

## Exact finite checks

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/torus_hardy_prime_factors.py`.
The [replay](../04-computation/experiments/torus_hardy_prime_factors.py)
compares every nonempty subset with the sequential test on all
$11^4=14641$ ordered quadruples of a specified eleven-label set
under three threshold and exclusion choices. It includes both
triangular and non-removable examples. Direct lattice counts through
4096 check the two local parameters. Independent factorization
and $b^2d^3$ enumeration agree in five intervals. The script also
checks the [autocorrelation dilation zeros](torus-hardy-autocorrelation.md)
symbolically and the exponent arithmetic at $80\le q<400$.
The [output](../04-computation/experiments/torus_hardy_prime_factors.txt)
is a finite check only. The moment and interval bounds are analytic.
