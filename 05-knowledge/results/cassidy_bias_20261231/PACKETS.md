# Matching intervals of labels after seeing the phases

**PROVED with the [complementary-prime reduction](../../../research/torus-hardy-spectator.md).** The test integral there allows arbitrary deletions of $M^{3/2}$ ordered pairs in a band. The signed sum permits larger, structured deletions. Partition either label axis into arbitrary intervals of at most $M^{1/2+\delta}$ integers. Match intervals in **any** order, after seeing all phases, and delete every coprime pair in every matched rectangle. Even the sum of the absolute costs of these rectangles is subpower. This persists with subpower many partners per interval. At $t\asymp M^{41/40}$, one such matching of full intervals can cover order $M^{3/2+43/448}$ positions before the arithmetic restrictions.

One can also erase the neighborhoods of arbitrary increasing or decreasing curves with slopes bounded above and away from zero in absolute value, as made precise below. The same estimates give a concentration requirement on a probability determined entirely by the primes outside the test vector.

## A pointwise square sum

Use $X=C^n$, [Cassidy's constant](../../../research/torus-cassidy-constant.md#the-named-constant), $M\ge1/2$, $\max(1,M)\le t\le X/\sqrt M$. Write $g$ for the complementary sum in [the spectator construction](../../../research/torus-hardy-spectator.md#probability-and-complement), $g_+$ for its [positive dilation series](../../../research/torus-hardy-spectator.md#the-positive-dilation-series), and $P$ for that probability measure. The normalization of $g$ includes the factor 4 in the disk counts. We will use the same deterministic coloring. For $M\ge2$ take
$$
   \tau=\min(3/2,\log_M t),\quad
   \delta=\min\{(21/2-5\tau)/56,(3/2-\tau)/4\},\qquad
   H=M^{1/2+\delta}.
$$
For bounded $M$ one may simply use $\delta=0$. Let $D$ be squarefree on the allowed primes of $g$, including $D=1$. For either sum restricted to labels divisible by $D$, denote its **actual complex summand** at label $m$ by $a_m$, zero outside the band. For any disjoint intervals of integers $I_j$ of cardinalities $\le H$,
$$
 \boxed{\qquad
           \sum_j\left|\sum_{m\in I_j}a_m\right|^2
                     \le X^{o(1)}D^{-3/2}.\qquad}                   \tag{1}
$$
The estimate holds pointwise for every choice of the intervals. For example a few exceptional intervals cannot carry a power-sized positive bias by themselves, even if chosen adaptively.

First, for $A(\theta)=\sum_m a_m e(m\theta)$ and every integer $1\le B\le H$ we have
$$
           \int_0^1 |A(\theta)|^2
             \left|\sum_{q=0}^{B-1}e(q\theta)\right|d\theta
                    \le X^{o(1)}D^{-3/2}.                          \tag{2}
$$
Indeed the [linear twist estimate](STRIPS.md#divisor-factors-and-the-target-norm) for each dilation holds for this $\delta$ by [the seven comparisons](CELLS.md#give-each-harmonic-its-actual-interval) at $z=0$. Its proof uses the Fejér weights through order $4H$, which also majorize the displayed weight up to a sum over dyadic orders. At $\delta=0$ there is no restriction on the upper radius, since the absolute Fejér count for a dilation $d$ gives $O_\epsilon(M^{-3/2+\epsilon}(M/d)(1+\sqrt M/d))$.

To see the Euler costs explicitly, removing the primes through $b^4$ in the spectator construction costs at most $\exp(O(b))=X^{o(1)}$ by the sum of $p^{-3/4}$, since $b=\lfloor n/u\rfloor$ and $u\to\infty$. Removing the additional spectator primes costs a bounded factor by (1) of that construction. At remaining split primes the local quotient relative to $r_2/4$ is $1-3z^2+2z^3$ or $2z(1-z)^2$ when forced by $D$. The latter costs at most $8p^{-3/4}$ in the absolute series, and the inert prime costs converge. The factor $8^{\omega(D)}$ is subpower since $D\le2M$ for a contributing term. For $g_+$ each $80^i2000^j$ multiplies the dilation and introduces $i+3j+1$ in the coefficient, with finite total weighted cost $\sum_{i,j}(i+3j+1)(80^i2000^j)^{-3/4}$. This uses the dilation estimate at the original $M,t$, keeping the same phase and twist on the final integer labels. Minkowski gives (2).

For aligned intervals $[jB,(j+1)B)$ the inner sums in (1) are precisely the Fourier coefficients, up to sign convention, of
$$
        \frac1B\sum_{l=0}^{B-1}
        A((s+l)/B)\overline{D_B((s+l)/B)},\qquad
        D_B(y)=\sum_{q=0}^{B-1}e(qy).
$$
The average of $|D_B((s+l)/B)|$ over $l$ is $O(\log(2B))$ uniformly in $s$ by the geometric sum. Cauchy with that weight, integration in $s$ and Parseval therefore bound the squared sums by (2) times a logarithm. For arbitrary intervals use the maximal aligned dyadic subintervals in each. There are at most two per scale per interval. Apply Cauchy inside each interval, then use disjointness at each scale. This proves (1).

## What can be deleted from the coprime test

Write $T_n$ for the integral of the real part of $\overline g\,g_+$ restricted to pairs of coprime labels. At a point of the cap take a family of rectangles $I_j\times J_j$ with both side lengths at most $H$. Suppose on either projected axis the interval multiplicity is at most $K$. For the sum $B_j$ of all coprime products in that rectangle,
$$
                          \sum_j |B_j|\le K X^{o(1)} .              \tag{3}
$$
Use Möbius inversion on the common divisor $D$, necessarily supported on the primes of $g$. For each axis split its intervals into at most $K$ disjoint families by processing in order of left endpoint and reusing a color when the preceding interval has ended. Apply (1) on each family, then Cauchy across rectangle indices. The cost for this $D$ is $K X^{o(1)}D^{-3/2}$. Sum over $D$.

For a deletion take disjoint rectangles, with measurable choices and $K=X^{o(1)}$. Integrate (3) against $P$. By [the positive comparison (7) and (8)](../../../research/torus-hardy-spectator.md#large-eigenvalues-determined-by-the-spectators) the one-sided subpower bound for the remaining real integral is **equivalent to Hardy**. On a subsequence with exponent $\sigma>0$ in (4) there, even $K\le X^{2\sigma-\epsilon}$ for fixed $\epsilon>0$ costs a vanishing fraction of the signal. This is a lower bound on the number of distinct interval partners needed for a power excess. It does not permit choosing signs independently inside the rectangles.

Here is a curved version. Within the band take the region between two monotone functions of the first label with vertical separation $O(H)$, each satisfying
$$
              c|x-y|\le |f(x)-f(y)|\le C_1|x-y|
$$
on the band for fixed $0<c<C_1$. Use any strict or weak boundary conventions. Cover the integer pairs of the region by maximal aligned dyadic squares of side at most the largest dyadic integer $\le H$. At the top scale every projected interval has bounded multiplicity by the width and the two Lipschitz bounds. At any smaller scale a square has a parent containing a pair outside the region. Hence it lies within $O(\text{side})$ of one of the two boundaries in vertical distance, and within the corresponding horizontal distance by the inverse bound. This gives bounded projected multiplicity at each scale. To avoid extra vertical edges, extend the functions outside the band by linear continuations of the same monotonicity with fixed nonzero slopes and perform the decomposition before restricting to the band. Equivalently retain top squares meeting the band and use the width bound on its $O(H)$ enlargement. Zero summands outside the band are harmless. Apply (3) separately at each scale. In particular one may erase the full curved strip $|\sqrt m-\sqrt n|\le c_0 M^\delta$ for fixed $c_0$, since on comparable labels its two boundaries have the required slopes for large $M$.

## Where a positive exponent would put the probability

**CONDITIONAL.** Suppose along some sequence of caps $\log\|S\|_\infty/\log X\to\sigma>0$ for the full disk band. There exist measurable sets $E_n$ defined by the complementary test alone with
$$
        P(E_n)=1-o(1),\qquad
        \sup_{(M,t)\ {\rm in\ cap}}
         \frac{|\{s: |s-t|\le M^{-\delta},\ (M,s)\in E_n\}|}
              {2 M^{-\delta}}
                           \le X^{-2\sigma+o(1)}.                    \tag{4}
$$
Thus a probability made from the spectator primes would have to concentrate on sets occupying a power-small fraction of **every** indicated radius interval. At the cap boundary take the set empty outside the cap and keep the full denominator.

Indeed set $p=2u-2$, let $f$ be the initial rough sum, $A_p=\int |f|^p d\mu$. The law $|f|^p d\mu/A_p$ differs from $P$ in total variation by $O(1/u)$. Expand the $p$ factors in the two densities before normalizing and use Hölder and the [group approximations](../../../research/torus-hardy-synchronized.md#definitions-and-statements) to bound the integral of the absolute difference by $((1+u^{-2})^p-1)A_p$. The normalization changes by at most the same relative error. By the [cap maximum argument](../../../research/torus-hardy-spectator.md#tracking-the-exponent-at-each-cap), $\|f\|_p=X^{\sigma+o(1)}$. The rough law assigns mass $O(X^{-2}\mu(\mathcal H_X))=o(1)$ to $|f|<X^{-2/p}\|f\|_p$. On this law $|g-f|>|f|/2$ has probability at most $(2\|g-f\|_p/\|f\|_p)^p=o(1)$ by spectator deletion. Take
$$
               E_n=\{ |g|\ge X^{-2/p}\|f\|_p/2\}
                           \ \cap\ \mathcal H_X .
$$
The threshold can equally be set using $\|g\|_p/4$ instead of $\|f\|_p/2$ since the ratio of the norms tends to one. This latter choice uses only the complementary sum.

Finally the [short radius proof](CELLS.md#give-each-harmonic-its-actual-interval) at harmonic one, with the very same Euler costs as (2), gives average $|g|^2\le X^{o(1)}$ on every full interval in (4). Markov proves (4). In particular, replacing the radius under $P$ by a uniform displacement on that interval gives a law at total variation distance $1-o(1)$ from $P$ if $\sigma>0$. Bounding that distance away from one on all large caps would suffice for Hardy. The converse to this last sufficient condition has not been shown.

The obstruction left by (4) is localization of the spectator weight itself. Disjoint prime support determines the permitted labels. It does not supply a uniform distribution of their joint phases on short intervals.
