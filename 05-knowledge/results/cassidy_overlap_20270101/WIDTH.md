# Using the displacement as the first difference

**PROVED with the inputs below.** At large radii the radius integral itself supplies one of the four differences used in bounding a peak. Keeping its direction fixed lets the other three differences be shorter. At the upper exponent from the concurrent [angular resonance estimate](../../../research/torus-hardy-angular-resonance.md) this cuts the gap between the upper and lower exponents for overlap from $63/2945$ at the original width to $281/182590$ at a new, narrower width. The width changes in this comparison. A power gap remains, and the upper exponent need not be attained.

## A uniform local estimate

Take $M\ge2$, $\tau=\log_M t\in[17/10,2]$ and
$$
       \delta=\min\{(5/2-\tau)/17,(9/2-\tau)/62\},\qquad L=M^{-\delta}.
$$
For every positive integer $d$ and the smooth profile of [GROUPS](GROUPS.md#the-two-divisor-sums),
$$
 \frac1{2L}\int_{-L}^{L}
  \left|\sum_{m=dn}\frac{r_2(n)}4\,m^{-3/4}\phi(m/M)
                        e((t+v)\sqrt m)\right|^2dv
             \ll_\epsilon M^\epsilon d^{-3/2}.                    \tag{1}
$$
The same bound holds with $L$ multiplied by any fixed positive constant. We use only a smooth radius majorant with compact Fourier support, as in [STRIPS](../cassidy_bias_20261231/STRIPS.md#an-actual-short-interval-in-radius).

Use the divisor split and Cauchy expansion in [GROUPS](GROUPS.md#the-two-divisor-sums). Write $\xi=\log_M d$, $\mu=1-\xi$, $s=\delta-\xi/2$ and $A=M^a$, $B=M^b$, with $a=\mu/2-u$, $b=\mu/2+u$, $u\ge0$, up to fixed factors. As there, the diagonal costs $O(d^{-3/2})$. Each dyadic difference range $h\asymp J$ with $J\ll J_0=B M^{-1/2+\delta}$ costs
$$
          \ll M^\delta d^{-2}(J/J_0)
                     \max_{h\asymp J}|\mathcal T_h| ,
$$
where $\mathcal T_h$ is the sum over $i\asymp A$, $j\asymp B$, normalized by $AB$, with phase
$$
               t\sqrt{di}\,(\sqrt{j+h}-\sqrt j).
$$
The smooth amplitude has bounded scaled derivatives after fixing residue classes modulo four. Indeed the only new factor is the Fourier transform of the radius majorant at $L\sqrt{di}(\sqrt{j+h}-\sqrt j)$, whose argument and scaled derivatives are bounded. We can take $h>0$. Use trivial estimation if $s\le0$ or $J/J_0\ll M^{-s}$. It suffices elsewhere to prove $|\mathcal T_h|\ll_\epsilon M^{-s+\epsilon}$.

The fourth derivative in $j$ has fixed sign and size comparable to $G/B^4$ with $G=M^{\tau+\delta}J/J_0$. If $4b\ge\tau+\delta+12s$, [Heath-Brown, Theorem 1](https://arxiv.org/pdf/1601.04493#page=3), with $k=4$, and partial summation give the normalized bound
$$
      \ll_\epsilon M^\epsilon
               ((G/B^4)^{1/12}+B^{-1/12}+G^{-1/24}).
$$
Here $b\ge12s$ since $\tau\ge35\delta$, and $\tau+\delta-s\ge24s$. Thus we are left with
$$
           0\le u\le z-\xi,\qquad z=(\tau-2+13\delta)/4 .
$$

## Two choices of three more shifts

Use the [translated lattice argument](../../../research/torus-hardy-divisor-shifts.md#the-four-steps) on $\mathcal T_h$, with shifts divisible by four. In each row of the table the entries are exponents to base $M$ of the short and long sides, and a dash denotes no shift on that axis. Round nonempty sides within constant factors. The original $h$ is held fixed throughout.

| Range | $q$ | First box | Second box | Third box |
|---|---|---|---|---|
| $u\le s$ | $s$ | $(-,2q)$ | $(2q-u,2q+u)$ | $(4q-u,4q+u)$ |
| $u\ge s$ | $\max(s,u/4)$ | $(-,2q)$ | $(-,4q)$ | $(4q-u,4q+u)$ |

The box volumes have exponents $2q,4q,8q$. Each diagonal costs the reciprocal volume at its step. After three Cauchy inequalities an average absolute normalized terminal sum $\ll M^{-8q+\epsilon}$ therefore suffices. Bounded $M^q$ is trivial. The fixed $h$, the first shift, and in the second row the second shift are all on the long axis.

Write $x=i/A,\ y=j/B$ in centered coordinates and $v=x/y$. The terminal phase is the centered fourfold difference of $t\sqrt{dAB}\sqrt{xy}$. Its mixed derivative model has parameter
$$
      W\asymp M^w(J/J_0)\rho_1\rho_2\rho_3,\qquad
      w=\tau+\delta-3\mu/2+
       \begin{cases}8q-u,&u\le s,\\10q-2u,&u\ge s.\end{cases}
$$
Here $\rho_i\le1$ denotes the nonzero shift length in the scaled plane relative to its upper bound, with constants absorbed. For instance in the first row the three upper length scales are $M^{2q}/B$, $M^{2q-\mu/2}$ and $M^{4q-\mu/2}$. In either row the largest relative-to-band length is $O(M^{4q-\mu/2})$, including $h/B\ll M^{s-\mu/2}$. Centering the four segments cancels the linear errors, leaving $O(M^{w+8q-\mu})=O(1)$ with any fixed number of scaled derivatives. Its exponential goes in the amplitude. The inequalities just used are checked below.

For $u\le s$ the derivative profile is exactly the two-axial, two-variable-direction profile of [the angular calculation](../../../research/torus-hardy-divisor-shifts.md#angular-sublevels). Set $U=M^{4q-u}$, $W_0=M^w J/J_0$. The [averaged bound (10)](../../../research/torus-hardy-divisor-shifts.md#averaging-over-actual-integer-directions) gives, up to logarithms,
$$
    W_0/M^\mu + W_0^{1/6}/A + W_0^{-5/6}
          + W_0^{1/3}/(AU)+ W_0^{-1/2}/U.                        \tag{2}
$$
Only the last direction needs the angular average. The proof is uniform in the other variable direction. The fixed axial $h$ contributes no shell sum, and the three remaining dyadic shell masses are $O(\rho_i)$ each. Thus the same proof works with just these three averages. On a nonzero shell this mass estimate holds even for vectors on an axis, by counting the longer side and allowing zero on the shorter one.

For $u\ge s$ there are **three** long-axis derivatives and a final unit direction $(c,e)$. Up to a fixed constant the profile is
$$
 H=y^{-3}f(v),\quad f(v)=v^{-1/2}(c-5ev).
$$
Direct differentiation gives
$$
 \det H''=5y^{-10}v^{-3}(c^2-14cev-35e^2v^2),
       \qquad H_{yy}=(35/4)y^{-5}v^{-1/2}(c-9ev).
$$
The first polynomial has only simple roots on the compact positive ratio interval, uniformly at its zeros, and the two displayed quantities have no common zero. Also $f,f'$ never vanish together. Hence at small determinant one can **always use the long axis** first in Poisson summation.

More explicitly, on boundedly many uniform patches either the determinant is bounded below in magnitude or $|H_{yy}|\gg1$. The first case costs $O(W/M^\mu+1/A+1/W)$ for $W\ge2$. In the second, [the stationary-frequency calculation (7)–(9)](../../../research/torus-hardy-divisor-shifts.md#counting-stationary-frequencies) applies with first lattice length comparable to $B$ and second to $A$. At determinant sizes above $\eta=W^{-1/3}$ the second derivative bound gives, after summing the $O(1+W/B)$ frequencies,
$$
         \ll W/M^\mu+1/A+\eta^{-1/2}(1/B+1/W)
$$
up to logarithms. Below cutoff the ratio sublevel length is $O(\eta)$ by simplicity. The nonzero frequencies cost $O((\sqrt W\,\eta/B+\sqrt W/M^\mu)\log(2W))$. At zero frequency a stationary point in this sublevel would force $f$ and $f'$ both small in the inverted or original ratio, impossible by compactness for small enough $\eta$. Bounded $W$ is harmless. Sum the three length shells as before, using $W^{-5/6}$ also for $W<2$. The result is
$$
                 W_0/M^\mu+1/A+W_0^{1/6}/B+W_0^{-5/6}             \tag{3}
$$
up to logarithms. The $B$ in the third term matters in the unbalanced range.

## Margins

Use $M^{w-s}\ll W_0\ll M^w$. Relative to $M^{-8q}$ the five margins in (2) are
$$
 \mu-w-8q,\quad a-w/6-8q,\quad 5(w-s)/6-8q,\quad
 a+4q-u-w/3-8q,\quad (w-s)/2+4q-u-8q .
$$
The margins in (3) are
$$
 \mu-w-8q,\quad a-8q,\quad b-w/6-8q,\quad 5(w-s)/6-8q .
$$
All are nonnegative, with $\mu/2-4q>0$. In the first row it suffices to check $0\le\xi\le2\delta$, $0\le u\le s$. In the second row take $0\le\xi\le\min(2\delta,2(z-\delta))$, $s\le u\le z-\xi$, testing both $q=s$ and $q=u/4$ for the affine margins. The side constraint $4q\ge u$ holds for their maximum. The successive endpoints are affine between $\tau=17/10,157/90,43/24,2$, where the interior breakpoints correspond to the two choices for $\delta$ and $z=2\delta$. The [exact output](widthcheck.out) checks all endpoints, including the first two zero margins at $\tau=157/90$. This proves (1). Run `python3 -B widthcheck.py | diff -u widthcheck.out -` here.

## A narrower overlap test

Use the cap and coloring of [OVERLAP](OVERLAP.md), adding the radius tests (1) by the same finite-grid argument. The uniform $d^{-3/4}$ norm saving is precisely what is needed for its Euler comparison. Use the following width in $y=t\sqrt M$,
$$
  W_{\rm new}=
   \begin{cases}
     M^{1/2-\delta},&M\ge2,\quad17/10\le\log_M t\le2,\\
     \min(\sqrt M,y^{1/4}),&M\ge2\text{ otherwise},\\
     \sqrt M,&M<2.
   \end{cases}
$$
Outside the new range use [GROUPS](GROUPS.md). The extra local tests are imposed on the same coloring as all earlier tests. In particular the upper bound of OVERLAP applies to this kernel and all the original kernels simultaneously.

Suppose along a subsequence $\sigma_n=\log_X\|S\|_\infty\to\sigma$ with
$$
       201/2000\le\sigma\le297/2945,\qquad
       m_* =2(1-208\sigma/27),\qquad B=(26m_*+1)/62.
$$
For the spectator order $p=2u_n-2$, where $u_n=1+\lfloor\log_2 n\rfloor$, we have
$$
           X^{-B-o(1)}\ \le\ \mathcal O(P,W_{\rm new})\
                         \le\ X^{-2\sigma+o(1)}.                    \tag{4}
$$
In fact [the peak location constraints (7)](RADIAL.md#keeping-the-scale-of-a-large-disk-value) give on a set of probability $1-o(1)$
$$
 m=\log_X M\le m_*+o(1),\qquad
 r=\log_X t\ge 208\sigma/27-o(1),\qquad
          \tau\ge 1/m_*-1/2-o(1)>17/10 .
$$
For $\tau>2$, $r+m/2\le1$ gives $m<2/5$, hence $\log_X W_{\rm new}\le1/5$. In the new range the width exponent is
$$
 \max\{(6m+r)/17, ((53/2)m+r)/62\}
        \le \max\{((11/2)m_*+1)/17,(26m_*+1)/62\}+o(1)
        = B+o(1).
$$
The last equality and $B>1/5$ hold throughout the stated interval by the endpoint checks. Apply [the comparison of kernels](RADIAL.md#from-derivatives-to-actual-overlap) before any power rescaling to get the lower bound. This step uses no implication from overlap at a narrow width to the same overlap at a larger one.

## One bit near the upper endpoint

In the [prediction test](BITS.md) use an initial cell length $D=2^{\lceil B\log_2 X\rceil}$ and the same terminal length at most $1/n$. At the above subsequence and spectator order the success probability satisfies
$$
                       s_{n,p}\ge 1/2+\sigma/B-o(1).               \tag{5}
$$
Indeed intersect the high-value event used in that test with $M\ge2$, $m\le m_*+o(1)$ and $t\ge M^{17/10}$, choosing the vanishing slack to preserve $1-o(1)$ mass. The location proof applies to the law proportional to $|f|^p$ itself. At fixed $M$ these geometric restrictions intersect the cap in a single interval or the empty set. On this interval $W_{\rm new}\le X^{B+o(1)}$ by the argument above, independently of the high-value condition. The rightward interval covering in BITS therefore bounds the integral of $|f|^2$ on the restricted part of any initial cell by $D X^{o(1)}$, including its final overrun. The entropy bound there is unchanged, and the number of levels is now $(B+o(1))\log_2 X$. This gives (5) for the predictor that uses one unused prime group, without asking it to enforce the geometric restrictions.

At hypothetical saturation of the [angular bound](../../../research/torus-hardy-angular-resonance.md), the exponents in (4) and success in (5) become
$$
    B=\frac{37109}{182590},\qquad
    2\sigma=\frac{36828}{182590},\qquad
    s_{n,p}\ge\frac{73937}{74218}-o(1).
$$
The last fraction is about $0.996214$. This is a lower bound **conditional on saturation**, not measured prediction performance. The two exponents in (4) remain separated even there. Ruling out such high prediction success would exclude saturation. Proving Hardy via overlap still requires a subpower lower bound over the whole range of potential positive exponents.
