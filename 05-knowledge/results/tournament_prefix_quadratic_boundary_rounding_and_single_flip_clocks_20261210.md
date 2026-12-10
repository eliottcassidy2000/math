# Least rounding periods for prefix flips, including boundary optima

December 10, 2026. Extend [Euler's 33-clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796883157651029) for the [prefix-flip quadratic](tournament_prefix_ray_laplacian_for_simultaneous_signed_edge_flips_20261210.md). When its Hessian is positive definite on centered cumulative populations, the denominator of the continuous optimum is not merely a possible rounding period: it is the **least eventual period** of the correction on the full integer population sequence. This remains true when some optimal populations are zero and their nonnegativity constraints are active. For a single flipped edge, the denominator has a closed gcd rule.

## Boundary rounding theorem

Let a rational quadratic on the population simplex have positive definite Hessian on the sum-zero space, after changing to cumulative coordinates if desired. Write \(x_*\) for its unique continuous minimizer. It is rational: impose the zero coordinates of its optimal face and solve the linear stationary equations on that face. Write \(D=\min\{d>0:d x_*\in\mathbb Z^r\}\). Scale the objective homogeneously to population \(n\) and subtract the continuous minimum \(n^2 f(x_*)\).

By the multiplier equations, the exact remaining loss at a feasible integer count vector \(m\) is a positive definite quadratic in \(m-nx_*\), plus
\[
 n\sum_{i:x_{*,i}=0}\mu_i m_i,\qquad \mu_i\ge0.
\]
For a direct derivation in the cumulative coordinates of the prefix theorem, use \(x_i=1/r+q_{i+1}-q_i\); the gradient at the optimum is the transpose of that difference map applied to the nonnegative multipliers \(\mu_i\). Taylor expansion is exact because the function is quadratic.

Floor the cumulative sums of \(n x_*\), then take differences. This gives a feasible integer population with \(m_i=0\) whenever \(x_{*,i}=0\), and all cumulative errors bounded by one. In particular there is a loss bound independent of \(n\), even at a boundary optimum. Eventually every true minimizer must have \(m_i=0\) wherever \(\mu_i>0\), since one unit there would cost order \(n\). The remaining quadratic bounds all errors uniformly. At coordinates with \(x_{*,i}>0\), integer nonnegativity is then automatic for large \(n\). At zero coordinates the residual sign or equality constraints on errors do not depend on \(n\).

Consequently, for all sufficiently large \(n\), the correction is exactly the minimum of a fixed positive quadratic on a lattice coset determined by \(n\bmod D\), with those fixed zero-coordinate constraints. It vanishes if and only if \(n x_*\) is integral: the positive quadratic forces the error vector to vanish. Its zeros are therefore precisely the multiples of \(D\), so its least eventual period is \(D\). On an odd-only subsequence one must check the restriction of this clock; an even \(D\) then has no zero residue in the sampled subsequence.

## One flipped edge

For the single edge \((0,b)\), \(2\le b\le r-2\) and \(r>4\), set \(\ell=b/r\). The continuous score coefficient is
\[
 C_r-\ell(1-\ell)+\frac{(1-2\ell)^2}{r-4}.
\]
Its cumulative correction \(q_*\) has only two nonzero coordinates (or is zero in the balanced case): \(q_0=(1-2\ell)/(r-4)\), \(q_b=-q_0\). Its population vector has numerator \(r-4\) in denominator \(r(r-4)\), with changes \(\pm(r-2b)\) at the four boundary rays. The changes cannot make a population negative because \(2\le b\le r-2\); equality is allowed at the common-triple boundary \(b=2\). Therefore the least eventual full rounding period is
\[
 \boxed{D=\frac{r(r-4)}{\gcd(r-4,r-2b)}.}
\]
For instance the unbalanced common-pair cuts at ten give period \(30\), while the balanced cut has period \(10\). The single-edge cuts \(b=3,4,5\) at eleven all have period \(77\), unlike the two-edge example's \(33\).

## Exact ten-mask common-pair corrections

At \(r=10\), the corrections to \(n^2\) times the continuous score coefficient, sampled in ascending odd residue order, are:

| cut \(b\) | continuous coefficient | list denominator | least period in \(n\) on odd orders | valid for odd \(n\ge\) |
|---:|---:|---:|---:|---:|
| 3 | \(473/120\) | 120 | 30 | 49 |
| 4 | \(467/120\) | 120 | 30 | 25 |
| 5 | \(31/8\) | 8 | 10 | 17 |

The numerator lists are:
* \(b=3\): \(473,297,305,257,393,353,377,345,377,353,393,257,305,297,473\).
* \(b=4\): \(467,483,395,323,387,467,323,315,323,467,387,323,395,483,467\).
* \(b=5\): \(31,31,23,31,31\).

These are attained prefix-ray scores, not claimed global signed optima. Each list has no shorter period, as follows by direct inspection (for \(b=3,4\) the middle entry is unique in its list).

For replay, pin the uncentered cumulative error at \(e_0=0\), and multiply cumulative errors by \(D\). The metric in this gauge, before division by \(2D^2\), is
\[
 r\sum_i\delta_i^2-2\delta_b^2-(\sum_i\delta_i)^2 .
\]
A sum-indexed dynamic program minimizes its first two terms at each fixed final sum. When the heap of cumulative rounding errors is rounded down, its centered variance is at most \(r/4\); hence the loss is at most \(r^2/8\). The smallest Hessian eigenvalue is \(r-4\), so no minimizing candidate has an uncentered error larger than \(r/\sqrt{2(r-4)}\) in absolute value. This gives a finite search on every residue. Using the maximum loss \(B\) found by the search sharpens the bound on a population-coordinate error to \(2\sqrt{B/(r-4)}\). That error is less than or equal to \(n\min x_*\) at the table's stated thresholds, so nonnegativity does not cut any of the unconstrained lattice proposals there.

~~~python
from fractions import Fraction as F
from math import gcd, isqrt

def replay(r,b):
    top=[r-4+(2*b-r)*(2*(i<b)-((i-1)%r<b)-((i+1)%r<b))
         for i in range(r)]
    den=r*(r-4)
    g=gcd(den,*top)
    D=den//g
    cum=[0]
    for x in top[:-1]: cum.append(cum[-1]+x//g)
    lim=isqrt((r*D)**2//(2*(r-4)))
    loss=[]
    for n in range(D):
        dp={0:0}
        for i in range(1,r):
            new={}
            for z in range(-lim,lim+1):
                if (z+n*cum[i])%D: continue
                for s,v in dp.items():
                    t=s+z
                    e=v+(r-2*(i==b))*z*z
                    new[t]=min(new.get(t,e),e)
            dp=new
        loss.append(F(min(v-s*s for s,v in dp.items()),2*D*D))
    assert [i for i,v in enumerate(loss) if not v]==[0]
    B=max(loss)
    threshold=next(n for n in range(1,200,2)
                   if F(n*min(top),den)**2>=4*B/(r-4))
    return D,threshold,loss[1::2]

assert [(replay(10,b)[0],replay(10,b)[1]) for b in (3,4,5)]==[(30,49),(30,25),(10,17)]
~~~

The period measures a lattice denominator created by the seam correction, not the number of masks alone. The same metric proof explains why a boundary ray at zero mass does not break the eventual clock.
