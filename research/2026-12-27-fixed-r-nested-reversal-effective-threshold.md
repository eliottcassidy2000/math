# A polynomial effective threshold for the nested r-reversal extremizer

Fix r>=2. Reverse exactly r distinct arcs in a transitive named order
on n sites. Let k=n-2r and set

    K_r=ceil(4(r+1)^2 ln(r+1)).

For every k>=K_r the unique maximizer of the Hamilton-path count is the
fully nested reversal matching

    {(i,n-1-i): 0<=i<r}.

In particular the eventual nested theorem has an explicit threshold
O(r^2 log r), not merely an ineffective sufficiently-large-n statement.
The [exact r=3 theorem](https://github.com/eliottcassidy2000/math/commit/677f59e51d4427fb316bae1b8b47c237051176c6)
and [r=4 theorem](https://github.com/eliottcassidy2000/math/commit/0c57f4dda401b520fb3bc09561929c88394ada39)
are much sharper in those small cases (n>=7 and n>=10 respectively),
and r=4 has genuine smaller-order shared-endpoint exceptions.

## 1. Uniform separation of endpoint geometries

A Hamilton path uses s<=r backward arcs, in an ordered list, and has
s+1 ascending runs. For s<r there are at most r!/(r-s)! ordered
choices of descents, and at most (s+1)^n ways to assign all vertices
to the corresponding ascending runs. Summing these upper bounds gives
<e*r!*r^n. If the r reversed arcs share an endpoint, use of all r
is either impossible or requires two descents consecutive at their
shared vertex, forcing a singleton run. All remaining unmarked
vertices then have at most r available runs; all-r contribution
<=r!*r^n. Thus every shared-endpoint geometry has H<4*r!*r^(k+2r).

Otherwise endpoints are pairwise disjoint. A specific ordered list of
all r backward arcs forces all 2r endpoints into the run boundaries;
ordinary vertices have at most r+1 run choices. Hence at most
r! (r+1)^k all-r paths. For the separated geometry (all low heads
before all high tails), with every ordinary vertex in their common
middle interval, equality holds for every matching: all r! descent
orders and all (r+1)^k assignments work.

Every different disjoint geometry loses at least
(r+1)^k/(r+1) from that all-r contribution when k>=1:
* if some low head a_i exceeds a high tail b_j of a different
  reversal, the descent order placing i directly before j has no
  legal intermediate ascending run, so it loses (r+1)^k;
* otherwise the heads and tails are separated. If any ordinary
  vertex lies below a head or above a tail, in every descent order
  at least one ascending run excludes that vertex, losing at least
  r!*(r+1)^(k-1).

The lower-order contribution is bounded by 4*r!*r^(k+2r).
Therefore these geometries cannot maximize whenever

    ((r+1)/r)^k > 4(r+1)r! r^(2r).

The proposed K_r satisfies this strictly: ln(1+1/r)>=1/(r+1)
while ln RHS <=(3r+3) ln(r+1), using r!<=r^r.
The nested geometry has at least r!(r+1)^k valid all-r paths.

## 2. Effective comparison of the central matchings

Now all 2r endpoints are the first and last r sites, and all
ordinary sites are in the center. Index left heads by i=0..r-1;
the right tail matched to head i has rank pi(i), also zero-based
in increasing order. The all-r contribution is identical for
every permutation pi, namely r! (r+1)^k.

For paths using r-1 backward arcs, omit pair i. The unused left
endpoint can occupy i+1 ascending runs and the unused right
endpoint can occupy r-pi(i) ascending runs, independently of
the order of the r-1 used arcs. To verify the first count: the
unused head is allowed in the first run, and in each run starting
at a used head smaller than it. The second is symmetric, using
the last run and runs ending at greater used tails. All ordinary
sites have r run choices. The only forbidden forward contact
from the omitted reversal occurs when its two endpoints are
in the same run and every central site avoids that run. For
fixed assignment of endpoints and descent order this loses at
most (r-1)^k choices. With r choices of omitted pair, (r-1)!
orders, and at most r^2 placements, the error is <=r!*r^2 (r-1)^k.

With <=r-2 descents, sum all ordered-list and run assignments:
there are at most e*r! lists and at most (r-1)^(n) assignments.
Thus these contribute <=e*r! (r-1)^(2r+k). Combining yields the
uniform signed expansion

    H_pi = r! (r+1)^k + A_pi r^k + E_pi,
    A_pi=(r-1)! sum_{i=0}^{r-1}(i+1)(r-pi(i)),
    |E_pi| <= 4 r! r^(2r) (r-1)^k.

By strict rearrangement inequality, A_pi is uniquely largest
at pi(i)=r-1-i, where A=(r-1)! r(r+1)(2r+1)/6. Any other
permutation loses at least (r-1)! by integrality of the sum.
Therefore the nested matching strictly wins whenever

    (r/(r-1))^k > 8 r r^(2r).

Again K_r suffices: ln(r/(r-1))>=1/r and
ln(8 r r^(2r)) <=(2r+4) ln(r+1).

This proves the effective threshold, with no unbounded enumeration
and no spectral assumption about T. It is a bound inside the
fixed-r reversal family, not an unrestricted tournament extremum.
The proof also separates the roles of endpoint geometry (top
exponential base) and pairing order (second exponential base).
The exact small-r certificates demonstrate why signed lower
terms cannot simply be ignored before that threshold.
