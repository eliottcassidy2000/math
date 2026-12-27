# Hamilton-specific covariance bound: every fixed sample-cycle cumulant

For uniform labeled tournament T, let X be the incidence vector of a
uniform actual Hamilton path, h=E(X|T), C=Cov(X|T).
Write N=n-1 and M=n(n-1)/2. Then, in probability,

    max_e h_e = O_p(n^(-1+epsilon)) for every epsilon>0,
    ||C_offdiag||op = O_p(n^(-1+epsilon)),
    ||C||op = O_p(n^(-1+epsilon)).

These bounds exclude a contrast eigenvalue at scale n^(-1/2), unlike
abstract fixed-cardinality laws with the same first two collision banks.
In particular for every fixed integer q>=3,

    n^(q-2) tr(C^q) -> 2^(q-1),
    n^(q-2) cum(X_1^t X_2, X_2^t X_3, ..., X_q^t X_1 | T)
        -> 2^(q-1)

in probability. All distributions and matrices in the statement are
quenched, not pooled.

## 1. A Walsh polynomial for prescribed directed blocks

Represent the random tournament by independent Rademacher signs on each
unordered pair. For a set B of 0,1,2 prescribed directed arcs with disjoint
endpoints, define Z_B as the Hamilton count containing these directed
arcs divided by mu_B=(n-|B|)! 2^(-(N-|B|)), when T contains these arcs.
For estimates extend Z_B to all sign assignments by the polynomial

    Z_B = E_{uniform order pi containing B}
                 product_{a in pi minus B}(1+sgn_pi(a)*epsilon_a).

It does not depend on the signs on B. It agrees with the normalized
count when the prescribed directions hold. Z_empty=H/EH.
For a free unordered edge set S of size k its Walsh coefficient is zero
if S intersects B or S union B is not a disjoint union of paths, or if
the prescribed directions cannot coexist. Otherwise block contraction
gives the coefficient

    +/- 2^c0 / (n-|B|)_k,

provided every component containing no prescribed arc has even length;
otherwise reversal of that component gives zero. Here c0 counts the
components of S union B containing no B arc. The proof is simply that
each marked path is a single block in the order; unconstrained marked
paths have the two orientations with opposite signs for odd length,
whereas a prescribed directed edge fixes the orientation of its block.
Unused vertices are unmarked singleton blocks. All factorials are
falling factorials. The coefficient is at most 2^c/(n-|B|)_k, where c
is the number of nonempty components of S itself.

## 2. Uniform weighted Walsh bounds

For fixed k,c the number of k-edge linear forests with c nonempty
components on n labels is

    (n)_(k+c) binom(k-1,c-1)/(c! 2^c).

Indeed choose an ordered list of k+c distinct vertices, split it into
c blocks with positive edge-lengths, then divide by component order
and independent reversals. Since (n-j)_k >= ((n-j)/e)^k for j<=2
and admissible k, the sum of squared coefficient majorants over this
class is at most A^k n^(c-k)/c! times binom(k-1,c-1), for an absolute
A. For k<=n, n^(c-k)/c! <= 1/k! by comparing k!/c!<=n^(k-c).
Summing c gives a bound A_1^k/k!. Terms outside the admissible range
have zero coefficient. Thus the tail at k>n^(1/4) is smaller than every
power of n, even with any fixed exponential weighting W^k. In particular
for every W the weighted squared coefficient sum of Z_B is O_W(1),
uniformly in the labels and prescribed orientations.

For even s>=2 the elementary two-point hypercontractive inequality
gives ||f||_s^2 <= sum_S (s-1)^|S| hat f(S)^2 for a Rademacher polynomial.
For completeness the two-point inequality follows by expanding the even
binomial power and comparing coefficients with
(a^2+(s-1)b^2)^(s/2); for j>=1 the binomial ratio satisfies
C(s,2j)/C(s/2,j)=product_{i=0}^{j-1}(s-2i-1)/(2i+1)<=(s-1)^j.
Apply this to f=g+epsilon h in one variable and use Minkowski on the
s/2-norm, then induct on the variables. Therefore

    E |Z_B|^s = O_s(1)

uniformly in B. Conditioning on one or two signs increases any
nonnegative expectation by at most 4. Hence the same bounds apply on
actual prescribed orientation events. This argument uses no
multi-order moment expansion.

## 3. First and mixed prescribed-edge differences

Let e,f be disjoint directed edges, with arbitrary prescribed signs.
We prove in the unconditioned Walsh space (and hence also when T has
these prescribed signs)

    E |Z_e-Z_empty|^2 = O(1/n),
    E |Z_ef-Z_e-Z_f+Z_empty|^2 = O(1/n^2).                (1)

Here Z_ef means Z_{e,f}. Split S by how many of the two endpoint pairs
it touches. For a uniformly labeled forest type with k+c vertices,
the fraction touching a fixed pair is at most 2(k+c)/n. The fraction
touching both disjoint pairs is at most
4(k+c)(k+c-1)/(n(n-1)). These bounds apply to sums of the coefficient
majorants, independent of the forest type.

For small k<=n^(1/4), let alpha_j=(n-j)_k^(-1). Uniformly for j=0,1,2,
first differences of alpha are O(k/n) alpha_2, second differences
O(k(k+1)/n^2) alpha_2. This follows by differentiating as a function
of real j: its logarithmic derivative is sum_{i<k}1/(n-j-i), and
the second derivative has also the corresponding sum of squares.
The denominator majorant alpha_2 obeys the same factorial estimate.

If S touches neither endpoint pair, adding either prescribed block
does not affect signs or c0. The mixed difference is therefore exactly
a second difference of alpha multiplied by its common signed numerator.
If S touches e's endpoints and not f's, then both differences obtained
by adding f are first differences of alpha (or both coefficients
vanish). Even if S includes e itself, both terms prescribing e vanish,
so this case is covered. The symmetric assertion holds when only f
is touched. If S touches both, bound the four coefficients separately
by 4*2^c alpha_2. Squaring and summing, with the contact count and
weighted factorial tails just proved, gives contributions
O(n^-4), O(n^-3), O(n^-2) respectively. For the single difference,
the same argument uses only the two cases untouched/touched,
giving O(n^-2)+O(n^-1). The high-k tail is superpolynomial.
Orthogonality of Walsh characters proves (1).

Crucially this is a mixed difference after normalizing by the correct
number of contracted blocks. A global random Hamilton-count fluctuation
cancels. Treating the two forced arcs as two unrelated count errors
would give only the weaker n^-1 bound for the squared norm.

## 4. From Walsh estimates to the actual covariance

Now choose e,f to be actual directed arcs of T; the above bounds remain
valid after summing over the two/four possible prescribed orientations
and restricting to the relevant signs. By uniformity and Markov,

    sum_e |Z_e-Z|^2 = O_p(n),
    sum_{e,f disjoint} |Z_ef-Z_e-Z_f+Z|^2 = O_p(n^2),
    sum_{e,f disjoint} Z_ef^2 = O_p(n^4),

where Z=Z_empty and sums use actual arcs. Also Z>=1/2 with probability
1-O(1/n), by the two-order Hamilton second moment.

For disjoint actual arcs h_e=(2/n) Z_e/Z and
h_ef=4/(n(n-1)) Z_ef/Z. Thus

    C_ef = (4/n^2) [
       (Z_ef-Z_e-Z_f+Z)/Z
       -(Z_e-Z)(Z_f-Z)/Z^2
       +Z_ef/((n-1) Z)].

The three summed squared bounds above, and
sum_{e,f} |Z_e-Z|^2 |Z_f-Z|^2=(sum_e |Z_e-Z|^2)^2,
show the matrix supported on disjoint arc pairs has Frobenius norm
O_p(1/n), hence the same operator bound.

For each fixed even s, the uniform s-moment bound and a union bound
over O(n^2) actual arcs yield max Z_e=O_p(n^(2/s)). Choose s large,
use Z>=1/2, and get max h_e=O_p(n^(-1+epsilon)) for every epsilon>0.

For the remaining offdiagonal entries the arcs share an endpoint.
For a fixed e the sum of h_ef over these f is <=2 h_e, since a Hamilton
path using e has at most two other adjacent edges. Also the sum of
h_f over arcs incident to either endpoint is <=4 (every path has
degree at most two at a vertex). Therefore the absolute row sum of
this symmetric adjacency-supported covariance matrix is <=6 h_e.
Its operator norm is <=6 max h_e. This proves the asserted operator
bounds, including diagonal C_ee<=h_e.

## 5. All fixed cycles

Use the two-path collision bank in [the quenched joint overlap proof](https://github.com/eliottcassidy2000/math/commit/2bcdd5dc4179681b43093002786099f67ccc7bb5):
V_1,V_2=O_p(1/n), hence for D=diag(C), E=C-D,
||E||F^2=O_p(1/n) (as in [the triangle proof](https://github.com/eliottcassidy2000/math/commit/a91ab01aaf30aa1bc472d7a9cb862f3c83d3c4ff)).
Write h=m_1*1+delta, m_1=2/n, sum delta=0, sum delta^2=V_1.
For fixed q>=3, Taylor expansion gives

    sum h_e^q = M m_1^q + O_q(max(h_e,m_1)^(q-2) V_1)
              = 2^(q-1)n^(2-q)(1+o_p(1)),

taking epsilon<1/(q-2). The diagonal factor (1-h_e)^q causes only
relative o_p(1). In expanding tr(C^q), every word with exactly one E
has zero trace (E has zero diagonal); each word with >=2 E is bounded
by ||E||F^2 times the product of operator norms of its other q-2
factors, by the Schatten Cauchy-Schwarz inequality. This is
O_p(n^(1-q+(q-2)epsilon))=o_p(n^(2-q)). Hence the trace limit.

For the uncentered mixed cumulant on the simple cycle of q distinct
sample labels, multilinearity of cumulants over independent samples
gives the exact identity

    kappa_q = tr(C^q)+q h^t C^(q-1) h.

One can see it by expanding each sample's two slots: connecting them
contributes covariance C, splitting them contributes two means h.
The product-cumulant is supported only on connected partitions of the
cycle's edge labels. Opening no vertex gives the cyclic trace; opening
one vertex gives the chain and there are q choices; opening >=2
vertices disconnects the edge labels and cancels in the cumulant.
This is the sample-cycle generalization of the elementary q=3 matrix
identity. C*1=0 by fixed Hamilton path length, so the chain remainder
is at most ||C||op^(q-1) V_1 = O_p(n^(-q+(q-1)epsilon)), negligible
at scale n^(2-q). This proves the claimed constant for every fixed q.

The distinction from the abstract two-shore contrast counterexample
is explicit: the latter violates the Hamilton-specific mixed
prescribed-edge difference (1). Neither arbitrary fixed weight nor
first and second collision moments alone suffice. No statement about
growing q, exact higher-order expansions, or all exceptional
tournaments is claimed.
