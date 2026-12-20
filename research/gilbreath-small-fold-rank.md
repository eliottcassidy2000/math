# Small absolute folds in a prime block cost physical length

**PROVED.** Suppose the actual \(6\to4\to3\to2\) path has a
four supported on \(u\) consecutive half-gaps. Let \(Y\) be the
span of their \(u+1\) prime vertices, and let \(R\) be the number
of runs of the levels
\[
                         a_i=\left\lfloor (g_i-2)/12\right\rfloor .
\]
Then
\[
                       u-R\ll\frac{Y}{(\log Y)^{3/2}}.        \tag{1}
\]
More generally, for each fixed \(r\ge2\), starts of \(r\) gaps
at one level number \(O_r(Y/(\log Y)^{(r+1)/2})\).
This complements the [level-change bound](gilbreath-six-arithmetic.md)
by using prime density and the actual span, in addition to
wheel admissibility.

Let \(X\) be the endpoint prime of the first failure. Since
\(Y\ll X^{21/40}\) by the
[three-decrease bound](gilbreath-three-decreases.md#application-to-the-path),
if a positive proportion of adjacencies have equal levels, then
\[
                     u\ll X^{21/40}/(\log X)^{3/2}.            \tag{2}
\]
The implied constant depends on the proportion. At the opposite
extreme, if \(u\gg X^{21/40}/\log X\), an overwhelming majority of
local windows have **no small fold at any positive depth inside
the window**. More precisely, for every fixed \(0\le\beta<1\)
there is a \(c>0\) such that the following holds. Put
\(r=\lfloor c\sqrt{\log\log Y}\rfloor\). Apart from
\(O(u\exp(-c\sqrt{\log\log Y}))\) starts, each complete
\(r\)-gap window of the core has all its positive-depth absolute
differences greater than \((\log Y)^\beta\). In particular the \(r\)-gap support of the first \(r-1\) steps carrying the four is exceptional. The estimates permit a single such
window. **OPEN.** They do not exclude an isolated winning origin.

## A rank count, uniform in the location of the interval

Consider every \(r\)-gap window wholly inside a numerical interval
of length \(Y\) on the actual consecutive odd primes. Use
\(g_i=(p_{i+1}-p_i)/2\), \(Dg_i=|g_{i+1}-g_i|\).
In its integer triangle record the direction of every comparison,
using the positive forward difference at a tie. Then every cell is
an integer linear form in the \(r\) input gaps. All positive-depth
forms vanish on the constant vector. The two extreme coefficients
on each support are units, by induction.

Let \(N_{r,\rho}(Y,B)\) count windows whose **positive-depth**
cells of height at most \(B\) span coefficient rank at least
\(\rho\) over the rationals. We take \(1\le\rho\le r-1\),
\(1\le B\le L=\log Y\). For fixed \(r\),
\[
 \boxed{\displaystyle
 N_{r,\rho}(Y,B)\ll_r \frac YL
            \left(\frac B L\right)^{\rho/(r-\rho+1)} .}        \tag{3}
\]
The rank refers to the linear forms **after** the comparison
directions are recorded. It does not refer to the numerical
rank of a table of folded words. In particular, low cells with
distinct rightmost input positions are automatically independent.
The same holds when each form uses a fresh input absent from
the preceding forms, whether on the left or the right.

To obtain (1), adjacent equal levels have \(Dg_i\le8\) since
the [free four](gilbreath-six-collatz.md#what-is-forced) has
all gaps two modulo four. The count of these pairs is \(u-R\).
On \(r\) consecutive gaps at one level all \(r-1\) first
differences have height at most eight and are independent.
Apply (3) with \(\rho=r-1\). For (2) use monotonicity of
\(Y/(\log Y)^{3/2}\) for large \(Y\). Likewise the same
argument with bound \(12b+8\) instead of eight counts
adjacent levels differing by at most \(b\), when this bound
does not exceed \(L\).

### Counting the shapes

Choose a truncation \(T\ge L\). A half-gap exceeding \(T\)
costs physical length greater than \(2T\), and spoils at most
\(r\) windows. This contributes at most \(rY/(2T)\) starts.
This step uses genuine adjacency, so the intervals of the gaps
have disjoint interiors.

For the rest, record the \(\binom r2\) comparison signs and
select \(\rho\) independent small cells. Write
\[
                 g=(t,t+v_2,\ldots,t+v_r).
\]
Given the signs and the selected cells, their readings depend
only on the \(v_i\). Removing the first coordinate preserves
their rank since every coefficient sum is zero. Choose pivot
columns deterministically. The readings, integers from zero
through \(\lfloor B\rfloor\), and the free \(v_i\) determine
the pivot variables uniquely. Reject nonintegral solutions as
well as any invalid signs. The number of possible vectors
\((0,v_2,\ldots,v_r)\) is at most
\[
       2^{\binom r2}\,r^{2\rho}(B+1)^\rho
                             (2\lfloor T\rfloor+1)^{r-1-\rho}.     \tag{4}
\]
For each vector the parameter \(t\) is still free. Keeping it
until the prime sieve is important. Every positive difference
of two prime offsets is of the form \(2h t+c\), \(1\le h\le r\).
Thus every collision factor can be averaged in the very same
variable, even for arbitrarily chosen independent cells.

### Uniform prime counting for fixed width

For fixed distinct offsets \(b_0=0<b_1<\cdots<b_r\) put
\(k=r+1\), \(V=\prod_{i<j}(b_j-b_i)\). The number of translates
with starting label in an interval of length \(Y\), all labels
prime, is
\[
             \ll_k\frac{Y}{L^k}
                        \prod_{p\mid V}(1-1/p)^{-k}.          \tag{5}
\]
Here is a derivation to clarify uniformity. In the
[elementary squared-divisor sieve](gilbreath-prime-strip-pins.md#the-elementary-sieve-used-above)
take cutoff \(D=\lfloor Y^{1/12}\rfloor\), retaining only
primes \(p>10k^2\) not dividing \(V\), each forbidding the
\(k\) classes of starts making a label zero. The proof there
through the quadratic form uses only that the number of
forbidden classes is less than \(p\). It gives
\(Y/G+O(D^4+D)\), the last term allowing starting primes at
most \(D\). Here
\[
 G=\sum_{d\le D}\prod_{p\mid d}\frac{k}{p-k}
\]
over squarefree products of the retained primes. Take \(k\)
pairwise coprime squarefree factors each at most \(D^{1/k}\)
on those primes. The total of their reciprocal products is
at most \(G\), by assigning each prime of the product to
one of the \(k\) factors.

Each separate reciprocal sum is
\(\gg_k L\prod_{p\mid V}(1-1/p)\), since deleting the forbidden
prime factors and squares from the harmonic sum costs at most
the corresponding geometric products and \(\sum_{j\ge1}j^{-2}\).
Requiring pairwise coprimality loses at most the fraction
\(\binom k2\sum_{n>10k^2}n^{-2}<1/2\), by removing a common
prime from the two affected factors. This proves (5).

For each shape in (4), average the product in (5) over all
valid integral \(1\le t\le T\). Its sum is \(O_r(T)\).
Indeed bound it by the product of the analogous factors for
the \(\binom k2\) differences separately, and use Hölder
with that exponent. Each individual difference \(2h t+c\)
is injective on the valid choices and lies in \([1,2rT]\).
For any fixed exponent \(A\), the needed estimate is
\[
        \sum_{n\le 2rT}\prod_{p\mid n}(1-1/p)^{-A}\ll_{A,r}T .
\]
Expand each factor as \(1+O_A(1/p)\) with a nonnegative
increment and sum the resulting squarefree divisor weights,
using convergence of \(\prod_p(1+O_A(1/p^2))\).
This averaging uses a shared additive translation of the gaps,
distinct from the [fixed-rail count](gilbreath-consecutive-rail-runs-tuple-sieve.md).

The resulting upper bound is
\[
           \ll_r Y/T + Y B^\rho T^{r-\rho}/L^{r+1}.
\]
Take \(T=L(L/B)^{\rho/(r-\rho+1)}\) to get (3).

## A growing number of small cells

Put \(\ell=\log L\). For fixed \(A\), \(2\le r\le A\ell\),
\(L\le T\le\exp(A\ell^2)\), one has
\[
 \frac{L}{Y}N_{r,\rho}(Y,B)
 \le \frac{rL}{2T}+
 \exp\left(\binom r2\log2+(r-\rho)\log(T/L)
             -\rho\log(L/B)+O_A(r\log\ell)\right).           \tag{6}
\]
The fixed-dimensional constants in (5) are not used here.
Instead each of the patterns counted by (4) and the extra
choice of \(t\) has at most
\(Y\exp(-(r+1)\ell+O_A(r\log\ell))\) prime translates,
by the [uniform tuple sieve](gilbreath_rare_affordable_origin_quadratic_loglog_20261214.md#uniform-sieve-at-this-span).
For clarity, the following direct verification also works on
an arbitrarily placed interval.

Take \(k=r+1\), an even \(J=2\lceil32k\ell\rceil\),
\(y=\exp(L/(8(J+1)))\) and \(z=\ell^6\).
For \(z<p\le y\) let \(\nu_p\) count the forbidden residues.
Writing \(\mu=\sum_p\nu_p/p\) over these primes, Mertens'
estimate gives
\[
      k\ell-O_A(k\log\ell)\le\mu\le 2k\ell .
\]
Indeed \(\sum_p(k-\nu_p)/p\le\log V/(z\log z)=o(1)\)
by counting colliding pairs, since \(V\le(2rT)^{\binom k2}\).
Apart from \(O(y)\) small initial primes, the
[even Bonferroni bound](gilbreath_near_logarithmic_prime_gap_variation_tail_20261214.md)
is at most
\[
 Y\left(e^{-\mu}+
          (e\mu/(J+1))^{J+1}\right)+O((J+1)(ky)^J).
\]
This follows by counting each intersection by the Chinese
remainder theorem. The next elementary symmetric sum in
\(\nu_p/p\) is at most \(\mu^{J+1}/(J+1)!\), and an
intersection of \(j\) sets costs at most \(k^j\) in rounding
error. The second term in parentheses is at most
\(\exp(-10k\ell)\), and the final error is \(O(Y^{1/4})\).
This proves the asserted tuple estimate and then (6).

For the growing windows claimed at the start, set
\(B=L^\beta\), \(r=\lfloor c\sqrt\ell\rfloor\),
\(\rho=1\) and \(T=L\exp(2c\sqrt\ell)\).
Choosing \(c\) small enough in terms of \(1-\beta\)
makes the exponential in (6) at most \(\exp(-c^2\ell)\).
The first term is \(O(\exp(-c\sqrt\ell))\).
Under the size hypothesis on \(u\) we have \(Y/L\ll u\).
A single small positive-depth cell has rank one, proving the
claim.

### Longer windows by inverting one boundary

For any fixed \(C>0\) and \(0\le\beta<1\), the conclusion about
windows with no small fold also holds for
\[
               r=\left\lfloor c\,\ell/\log\ell\right\rfloor
\]
with at most \(O_{C,\beta}(u\ell^{-C})\) exceptional starts.
Here \(c>0\) is sufficiently small depending on \(C,\beta\), and
we still assume \(u\gg X^{21/40}/\log X\).

In fact, for rank one in (6) replace \(\binom r2\log2\) by
\(r\log2\). Select one small cell of depth \(d\ge1\) and
specify all the gaps except the rightmost one in its support.
Starting with this unknown gap \(x\), the cell is obtained by
successive maps \(w\mapsto |w-a_j|\), \(0\le j<d\), where
the \(a_j\) depend only on the specified gaps. These are the
neighbors immediately to the left as one goes up the right
boundary of the cell's supporting triangle. For each reading
there are at most \(2^d\) choices of \(x\), by reversing the
maps. This costs no signs from the rest of the triangle.
Thus the number of truncated patterns is at most
\(r^2(B+1)2^{r-1}T^{r-1}\), giving the stated replacement by
the same growing tuple sieve.

Set \(B=L^\beta\) and \(T=L\ell^{C+2}\). For large \(Y\) one
can use \(A=1\) in the sieve. The first term of the resulting
bound is \(O(\ell^{-C})\), and the logarithm of the second is
at most
\[
      -(1-\beta)\ell +(C+2)r\log\ell+O(r\log\ell).
\]
Choose \(c\) small enough to make this at most
\(-(1-\beta)\ell/2\). Since \(Y/L\ll u\), the result follows.


### Few paid steps without a bound on their sizes

Another consequence is uniform in the seed height and in the
amounts of a fixed number of payments. Put
\[
 r=\lfloor\ell/\log2\rfloor,\qquad b\ge0\text{ fixed}.
\]
The number of \(r\)-gap windows admitting **any** larger-parent
path with at most \(b\) positive payments after its first step
is at most
\[
 \frac YL\exp\left[-\left(\frac1{2(b+3)\log2}+o(1)\right)
                                      \ell^2\right].           \tag{7}
\]
In fact each of the last \(r-2\) skipped siblings has positive
depth and uses one newly exposed extreme gap, with unit coefficient.
At least \(r-2-b\) have value zero. They give that much rank
regardless of turns, and even if the nonzero payments are huge.
Apply (6) with \(B=1\), \(\rho=r-2-b\) and
\(\log(T/L)=\ell^2/(2(b+3)\log2)\). The exponent for the
second term is \(-\ell^2/(2(b+3)\log2)+O_b(\ell\log\ell)\),
as claimed. Choosing \(A\) sufficiently large accommodates both
parameters. If the carried height just after the first step is
at most a fixed constant, that row-one reading adds one
independent form and \(b+3\) can be replaced by \(b+2\).

The earlier [whole-bill estimate](gilbreath_total_toll_route_count_superpolylog_exception_sieve_20261214.md)
gives better constants for bounded payments and bounded sources.
Here there is no total payment bound. In particular (7) also
controls potential additional winners of unbounded initial
height if they have few positive payments. It bounds windows
and hence, up to a factor \(r\), possible sources whose
\(r\)-gap supports are inside the interval. It does not require
that every additional winner have this property.

## Finite controls

**FINITE-EXACT.** Run the
[checker](../04-computation/experiments/gilbreath_small_fold_rank.py)
from the repository root.

    python3 -B 04-computation/experiments/gilbreath_small_fold_rank.py

For lengths 2 through 6, all half-gap words over 1 through 4
and thresholds 0, 1 and 2, it checks 16,368 encodings, including
translation invariance, recovery without collisions and the
distinct-endpoint rank bound. Separately the consecutive odd
primes through one million give 1,580 free-four cores beginning
with the specified source and first payment. They include 1,780
adjacent equal-level pairs counted with multiplicity across
windows. The longest core in this finite test has six gaps.
