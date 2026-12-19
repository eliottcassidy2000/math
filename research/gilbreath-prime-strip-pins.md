# Prime adjacency, omitted rough integers and orientation lists

**PROVED.** On the ordered bins of a sufficiently long genuine prime
block there is exactly one possible reconstruction consecutive in
*any* rough sieve, the actual primes. A single square detects the
exact cutoff. Even allowing arbitrary omissions, a second passing
orientation on a terminal block would require omitting
\(M^{1-o(1)}\) rough integers, where \(M\) is its last prime.
A separate list bound and an adaptive set of prime divisors work
without any adjacency requirement on the second word.

Throughout, take consecutive primes \(3<p_1<\cdots<p_m=M\),
\(m\ge2\), and write \(p_i=6k_i-1+2z_i\) with bits \(z_i\).
A lift is any strictly increasing \(q_i=6k_i-1+2z'_i\) on the very
same ordered bins, including repetitions. For real \(Z\ge3\) an
integer is \(Z\)-rough if it has no prime divisor at most \(Z\).
For a lift of rough labels define
\[
 D_Z(q)=\#\{n:q_1<n<q_m,\ n\text{ is }Z\text{-rough}\}-(m-2).
\]
Omissions may be placed anywhere, including at true primes. We impose
no affine relation on the labels. The
[affine obstruction](gilbreath-rough-affine-obstruction.md)
instead allows changing bins under its specified transformations.

## Exact adjacency at every cutoff

A repeated bin forces both signs in order. Necessarily \(Z<p_1\).
Indeed if \(Z\ge p_1\), the first label would have to be \(p_1+2\).
If composite this has a prime factor below \(p_1\). If prime it is
\(p_2\), and using it as the other choice in the first bin would
contradict the forced order there. Thus all actual primes are rough.
Moreover
\[
                       q_1<p_2,\qquad p_{m-1}<q_m .
\]
Equality at either end would again give a repeated bin in the wrong
order. Consequently the \(m-2\) true interior primes already account
for the entire available interior count when \(D_Z=0\).

Let \(C_Z\) count rough composites strictly between \(p_1,M\).
Since moving an endpoint by two crosses only an even integer,
\[
 D_Z(q)=C_Z+\frac{p_1-q_1+q_m-M}{2}.                    \tag{1}
\]
The intervals used here contain only integers greater than one.
Let
\[
 R=\#\{r\text{ prime}:\max(Z,\sqrt{p_1+2})<r\le\sqrt M\}.
\]
All \(R(R+1)/2\) unordered products with repetition are distinct
rough composites strictly between \(q_1\) and \(q_m\). In fact the
largest square is at most \(M-4\), since \(r^2+2\) is divisible by
three for \(r>3\) and both endpoints are odd. Thus
\[
                         D_Z(q)\ge R(R+1)/2 .           \tag{2}
\]
This count still applies if the lift itself selects some products.
Each selected composite displaces a rough prime from the list.

In particular let \(r_*\) be the largest prime at most \(\sqrt M\).
If \(r_*^2>p_1+2\), **the complete list of consecutive rough lifts**
is
\[
                 q=p,\qquad r_*\le Z<p_1 .             \tag{3}
\]
Indeed (2) excludes every lower cutoff. With zero omissions neither
endpoint can move outward, since the extra true endpoint would
exceed the interior capacity. At \(Z\ge r_*\) every composite at
most \(M\) is eliminated. Thus the whole list consists of actual
primes in \([p_1,M]\), which gives (3) and its converse.

### Short blocks and the endpoint exception

There is an exact rule even when the square test does not apply.
Assume \(3\le Z<p_1\). Mark \(p_1+2\) if \(p_1\equiv5\pmod6\)
and \(p_1+2<p_2\). Mark \(M-2\) if \(M\equiv1\pmod6\)
and \(M-2>p_{m-1}\). The marked numbers are composites. If any other
composite in \((p_1,M)\) is rough, no consecutive lift exists.
Otherwise take the true interior primes and move each endpoint
inward precisely when its marked number is rough. This is the unique
consecutive lift. Indeed an inward change skips only the true
endpoint and an even number. The two inward choices cannot cross,
since they remain in distinct bins. Each rough marked number would
be an extra interior label if its endpoint did not move.

There are therefore at most three different consecutive lifts over
**all** cutoffs. The block \(359,367,373,379\) attains three at
\(Z=7,13,19\), using \(361=19^2\) and \(377=13\cdot29\).
Even the strip test below can pass on both a short prime block and
a different consecutive rough lift. The words
\[
 (47,53,59,61,67,71,73,79),\qquad
 (49,53,59,61,67,71,73,77)
\]
both pass at depth seven. The second is consecutive at \(Z=5\).

## Strip information and the first forced change

For a label list \(a\) put \(g_i=(a_{i+1}-a_i)/2\),
\((Dx)_i=|x_{i+1}-x_i|\). A pass at depth \(u\), \(2\le u<m\),
requires \(D^{u-1}g\equiv1\pmod3\) throughout. This is necessary
for [the height-six route](gilbreath-six-collatz.md), and by itself
does not imply the route. On a common bin list two distinct passing
pairs of depth and signs, of depths at most \(U\), must differ
in **every** \(U+1\) consecutive vertices. For unequal depths the
lower pass makes all higher rows zero modulo three on a shared
block. For equal depth \(u\), agreement on \(u\) consecutive signs
already forces equality by the two-sided decoder. A unit change in
the next sign passes through integer folds preserving adjacency, so
at most one choice gives the required residue. This also explains
the [signed-row separation](gilbreath-reconstruction-separation.md).

Suppose the true word passes and the rough lift is a distinct
passing pair. Then
\[
 D_Z(q)\ge\left\lfloor\frac{m-2}{U+1}\right\rfloor,
 \qquad Z^2<p_{U+2}+2\quad(m\ge U+3).                    \tag{4}
\]
Every changed interior label is a composite, because its replacement
is between two genuine neighboring primes or would duplicate a
twin in the same bin. Each change omits the corresponding prime.
For the second assertion the first internal block of \(U+1\) vertices
must have a change, and its new composite exceeds \(Z^2\).
This locates the change, which is stronger than counting changes alone.

## Long blocks with arbitrary omissions

**PROVED using the short-interval prime estimate below.** Write
\(H=M-p_1\), and assume
\[
 H=M^{1-o(1)},\qquad H\le M/2,\qquad 2\le U=o(m).
\]
For any distinct passing rough lift of a passing source, uniformly in
the cutoff and in both depths up to \(U\),
\[
     D_Z(q)\gg\max\left(\frac{H^2}{M\log^2 M},\frac H U\right).
                                                               \tag{5}
\]
In particular the first term is \(M^{1-o(1)}\). No statement of a
positive limiting fraction of the primes is made.

Use the modulus-one case of the
[short-interval estimate, equation (1)](gilbreath-growing-depth-local-gcd.md).
For lengths \(X^{1-o(1)}\) in \([X,2X]\) it gives the prime
count asymptotic to length divided by \(\log X\). One may split
at length \(X^{2/3}/2\), with at most one shorter remainder and
summed error negligible compared with the main term.
In particular \(m\sim H/\log M\) and \(p_{U+2}+2<M-H/2\)
eventually. Hence \(Z<\sqrt{M-H/2}\) by (4). The primes in
\[
                   (\sqrt{M-H/2},\sqrt M]
\]
already give \(R\gg H/(\sqrt M\log M)\) and (2) proves the
first term. This square argument alone suffices for the exponent.

To get the second term, we count how often a rough composite can
sit **two away from a prime**. We will use the following elementary
sieve estimate, proved below. On an interval of length
\(M^{1-o(1)}\), prime labels \(t\) for which \(t\pm2\) is
\(Z\)-rough number at most
\[
                      O\left(\frac{H}{\log M\log Z}\right)      \tag{6}
\]
when the length is \(H\) and \(3\le Z\le M\).
On intervals of length \(H/r\), with \(r\le\sqrt M\) prime, the
number of primes \(s\) with \(rs\pm2\) prime is
\(O(H/(r\log^2 M))\) in the ranges below.

**First suppose \(Z>M^{1/3}\).** All changed interior labels are
products of two primes. Put
\[
 A=\sum_{Z<r\le\sqrt M}\frac1r
\]
over primes. For the smaller factor \(r\), apply the second sieve
bound to \(s\) between \((p_1-2)/r\) and \((M+2)/r\). Here we
count only interior changes, so the actual product is below \(M\).
Including both signs, at most \(O(HA/\log^2 M)\) changes are
possible. There must be \(\gg m/U\) by the block argument.

On the other hand the primes through \(\sqrt{M-H/4}\) in this sum
already contribute \(\gg A\). Indeed the portion discarded and
the retained portion above \(\sqrt{M-H/2}\) each have reciprocal
sum of order \(H/(M\log M)\) by the same short-interval estimate.
For every retained \(r\) choose a prime \(s\) in
\[
             ((M-H/8)/r,(M-H/16)/r].
\]
There are \(\gg H/(r\log M)\) choices, with \(s>r>Z\).
These distinct products lie strictly between the lift endpoints.
Thus \(D_Z(q)\gg HA/\log M\), which is at least a constant
times \((m/U)\log M\), as required.

**Now suppose \(3\le Z\le M^{1/3}\).** We claim there are
\(\gg H/\log Z\) rough composites between the lift endpoints.
For any fixed sufficiently small \(\eta>0\) and
\(M^\eta\le Z\le M^{1/3}\), take prime factors
\(M^{3/8}<r\le M^{2/5}\) and the same prime interval for \(s\).
Their count is \(\gg H/\log M\), using the prime number theorem
for the reciprocal sum over \(r\).

For the smaller cutoffs we record the elementary harmonic estimate
\[
 \sum_{\substack{1<a\le M^{1/4}\\a\text{ is }Z\text{-rough}}}
                   \frac1a\gg \frac{\log M}{\log Z}
          \qquad (3\le Z<M^\eta).                            \tag{7}
\]
Take the Euler product for primes \(Z<r\le M^\delta\), with
fixed small \(\delta>0\). Under its normalized reciprocal weights
the mean of \(\log a\) is \(\sum_{Z<r\le M^\delta}\log r/(r-1)
\ll\delta\log M\) by partial summation and the prime counting
bound. The total weight is \(\gg\delta\log M/\log Z\).
Indeed the full product through \(M^\delta\) dominates the
harmonic sum through that point. The full product through \(Z\)
is \(O(\log Z)\) by the same mean bound, since at least half its
weight lies on integers through \(Z^C\) for a large absolute
constant \(C\). Choose \(\delta\) small enough that at least half
the weight of the original product has \(a\le M^{1/4}\), and then
\(\eta\) small enough to absorb the removed term \(a=1\).
For each such \(a\) take the same prime interval for \(s\)
with \(a\) in place of \(r\). The products are distinct since
\(s\) is the unique largest prime factor. This proves the claim
by (7). As before all these composites count towards the lower
bound on omissions independently of their selection by the lift.
Combining (6) and the \(\gg m/U\) necessary changes gives
\(H/\log Z\gg (m/U)\log M\). This completes (5).

### Application to a terminal cone

For a hypothetical late first failure on the indicated branch,
the [three-decrease estimates](gilbreath-three-decreases.md) give
\(m=M^{1-o(1)}\) vertices and
\(U\ll M^{21/40}/\log M\) for the allowed depths. Cut the source
at \(M/2\) if needed, taking all vertices of the terminal suffix
above that point. The retained count is still \(M^{1-o(1)}\)
and so is its numerical span. A distinct passing pair cannot
become identical on that suffix by the shared-block argument.
Any omissions in the suffix are also omissions in the original list.
Thus (5) applies, and the square needed for (3) lies inside even
this suffix.

## Lists when no adjacency is required

Retain the long-block assumptions, now **without** assuming the source
passes. For \(3\le Z\le M\) let \(\mathcal L\) contain all passing
pairs of depth at most \(U\) with rough lifts on these bins.
Even allowing every seed and discarding the marked-core condition,
\[
                    |\mathcal L|\le 2^{O(U/\log Z)}.            \tag{8}
\]
In particular at most one pair survives for \(U\le c\log Z\)
with an absolute small \(c>0\).

In any block of \(U+1\) vertices the restriction map on
\(\mathcal L\) is injective by strip separation. A repeated bin
fixes its two signs. In a singleton bin a change of sign requires
the opposite label \(p_i\pm2\) to be rough. By (6) there are
\(O(m/\log Z)\) such sites in the whole list. Partition into
disjoint blocks of \(U+1\) and drop the remainder. Some block has
at most \(O(U/\log Z)\) available changes. Counting its possible
bit strings proves (8). If a source prime is itself divisible by
a tested prime, this can only reduce the number of options.

### An adaptive set of divisors for every depth up to U

There is also a single squarefree integer \(W\) such that every
true label is coprime to \(W\), and **at most one** passing pair
up to depth \(U\) has all its labels coprime to \(W\).
It can be chosen with
\[
 \omega(W)\ll U/\log(2U),\qquad
 \log W\ll U\left(1+\log\frac{\log M}{\log(2U)}\right).         \tag{9}
\]
Here \(\omega\) counts distinct prime factors. The modulus can
depend on the source, but the divisors do not depend on which
candidate is tested. In particular \(\log W=O_\kappa(U)\) when
\(U\ge M^\kappa\) for fixed \(\kappa>0\).

Drop the first and last vertices for block selection. At every
remaining singleton the opposite label is composite by adjacency.
Let \(d_i\) be its least prime factor. Put \(Y=2U\).
By (6) at most \(O(m/\log t)\) of these sites have \(d_i>t\)
for any \(Y\le t\le M\). Summing the identity
\(\log d_i=\log Y+\int_Y^{d_i}dt/t\) for \(d_i>Y\) gives
\[
 \sum_{d_i>Y}\log d_i
       \ll m\left(1+\log\frac{\log M}{\log Y}\right).
\]
By partitioning as above, some block of \(U+1\) has both the
count and sum at most three times their respective averages
over full blocks. Take all primes through \(Y\), and the distinct
additional \(d_i>Y\) from that block, as the factors of \(W\).
The prime counting and Chebyshev bounds for the first set and the
two averages give (9). Since \(Y=o(m)\) and
\(d_i\le\sqrt{M+2}\), none divides a true prime in this late
block. Every acceptable bit on the chosen block is now forced,
which proves uniqueness.

## The elementary sieve used above

For completeness consider an interval of length \(J\), a positive
integer \(A\) and one sign. To bound primes \(n\) with \(An\pm2\)
rough, put \(B=\lfloor J^{1/12}\rfloor\).
At every prime \(5\le r\le B\) forbid the class zero and, if
\(r\le Z\) and \(r\nmid A\), the additional class
\(An\equiv\mp2\pmod r\). The primes \(n\le B\) cost at most
\(B\) exceptions. For two prime values take \(Z=B\) and add
\(O(B)\) exceptions for \(An\pm2\le B\).
The cases used have \(A=1\) or a prime.

Write \(\nu(r)\) for the number of forbidden classes, and
\(g(r)=\nu(r)/r,\ h(r)=g(r)/(1-g(r))\), extended multiplicatively
on squarefree products of the sieving primes. For such \(d\) let
\(I_d(n)\) indicate simultaneous membership in the forbidden classes
at all \(r\mid d\), so \(I_1=1\). With all divisor sums below on
these products up to \(B\), put
\[
 G=\sum_{d\le B} h(d),\qquad
 \lambda_d=\frac{\mu(d)}{Gg(d)}
               \sum_{d\mid t,\ t\le B}h(t).
\]
Then \(\lambda_1=1\) and \(|\lambda_d|\le1\). For the latter,
each \(t=dk\) in the numerator permits all \(ek\), \(e\mid d\),
in \(G\), with total weight \(h(k)h(d)/g(d)\).
The square \((\sum\lambda_d I_d(n))^2\) majorizes survival.
By the Chinese remainder theorem its sum over the interval is
\[
 J\sum_{d,e}\lambda_d\lambda_e g([d,e])
     +O\left(\sum_{d,e}\nu([d,e])\right)
                 =J/G+O(B^4).
\]
Indeed \(\nu([d,e])\le[d,e]\le B^2\), and diagonalization gives
\[
 \sum_{d,e}\lambda_d\lambda_e g([d,e])
 =\sum_{t\le B}\frac1{h(t)}
           \left(\sum_{t\mid d}\lambda_d g(d)\right)^2
 =\sum_{t\le B}\frac{h(t)}{G^2}.
\]
The first equality uses \(1/g(n)=\sum_{t\mid n}1/h(t)\).
The inner sum is \(\mu(t)h(t)/G\) by divisor inversion.

For a lower bound for \(G\), take squarefree coprime
\(a\le\sqrt B,\ b\le\min(\sqrt B,Z)\), both coprime to
\(6A\). For a fixed product \(d=ab\) each prime assigned to \(b\)
has two classes, so the sum of \(1/(ab)\) over its allowable
factorizations is at most \(\nu(d)/d\le h(d)\).
The separate squarefree reciprocal sums through \(T\) are
\(\gg\log(2T)\) uniformly. Indeed removing powers of the primes
dividing \(6A\) and then square factors from the harmonic sum costs
at most \(\prod_{r\mid6A}(1-1/r)^{-1}\sum_{j\ge1}j^{-2}\),
bounded here. Requiring coprimality of the two factors removes
at most the fraction \(\sum_{r\ge5}r^{-2}<1\), by removing a
common prime from both. This proves
\[
        G\gg\log(2B)\log(2\min(\sqrt B,Z)).
\]
For \(J=H\), \(Z\le M\), both logarithms have the respective
orders \(\log M\) and \(\log Z\). For \(J\asymp H/r\) and
\(Z=B\) they both have order \(\log M\) since \(r\le\sqrt M\).
This proves the sieve estimates used above.

## Scope and finite controls

**OPEN.** A genuine prime strip can coincide with the unique
reconstruction picked by the divisors. The estimates forbid certain
competitors and quantify the omissions needed by others. They do
not produce a competitor from a persistent route or exclude the
single genuine strip at every entrance depth.

**FINITE-EXACT.** Run the
[checker](../04-computation/experiments/gilbreath_prime_strip_pins.py)
from the repository root.

    python3 -B 04-computation/experiments/gilbreath_prime_strip_pins.py

The checker takes every 2 through 7 consecutive primes above 3
through 1,500, every strictly increasing lift on the same bins,
and cutoffs at the primes 3 through 41 together with the initial
prime. On 1,401 source blocks and 18,147 block-cutoff pairs,
57,471 rough lifts pass the omission identities and inequalities.
All 2,237 instances meeting the square hypothesis obey (3).
Every nonempty bounded-depth list is checked by restriction to
every eligible block, including 8,373 lists of size above one.
Separate controls replay the two endpoint examples and verify
the exact rational sieve weights at \(B=55\), for
\((A,Z)=(1,11),(7,55),(59,55)\), including the quadratic form
and the pointwise majorant on integers 1 through 2,048.
