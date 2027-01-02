# Moving the difference to the other divisor

**PROVED.** In [the short-interval absolute estimates](../cassidy_bias_20261231/CELLS.md) and the [interval matching and spectator concentration results](../cassidy_bias_20261231/PACKETS.md), the admissible radius and squared-label widths improve to
$$
 \boxed{\quad M^{-\delta},\quad M^{1/2+\delta},\qquad
          \delta=\frac{3/2-\tau}{4}\quad (1\le \tau\le 3/2).\quad}
$$
Here $M\ll |t|\ll M^\tau$, and $\delta=0$ remains available at all larger radii. At $t\asymp M^{41/40}$ this gives $\delta=19/160$, up from $43/448$. In the integer test the block term in the bound for the sum of absolute products becomes $X^{313/480}$ rows in place of $X^{907/1344}$. Here $X$ denotes the squared-label scale in that test. The new width reaches the mixed diagonal constraint of the two-factor estimate. It still allows a single exceptionally high peak.

The first obstacle in [the short-difference argument](../cassidy_bias_20261231/STRIPS.md) was the term $Q^6/A$ from curvature. At the largest shift lengths the integer corrections to a rational slope cost too much if counted separately. We average the numerator and denominator of a **second** rational slope against the first. When the shift length outgrows this estimate we shift the longer divisor instead. The cubic terms then enter as two separated corrections with a square-root cost in their respective sizes.

## Counting two rational slopes

For $1\le Q\ll A^{3/5}$, let
$$
            x_{a,q}=(\sqrt{a+q}-\sqrt a)\sqrt A/Q,
            \qquad a\asymp A,\quad q\asymp Q
$$
with positive integer indices. For $Z\ge1$, the number of ordered pairs with $|x_{a,q}-x_{a',q'}|\ll 1/Z$ is
$$
                    \ll_\epsilon A^\epsilon
                     \left(AQ+\frac{A^2 Q^2}{Z}\right).             \tag{1}
$$
All comparability constants are fixed. We give a proof using only first and second derivatives, Fourier majorization, and spacing of reduced fractions.

Let $w=\sqrt{a+q}-\sqrt a$ and $u=q'/q$. Since $4a+2q=q^2/w^2+w^2$, the condition implies
$$
 |a'-F(a)|\ll A/Z,\qquad
 F(a)=u^2(a+q/2)-q'/2+(1-u^2)w^2/4 .
$$
If $Z\ll A$ use the interval length and a constant per $a$. For $q=q'$ use $O(A+A^2/Z)$ for each $q$. When $Q\le A^{1/3}$ the last correction is $O(Q^2/A)$. The linear part modulo one has spacing $(q,q')^2/q^2$ in a period of length $q^2/(q,q')^2\ll A$. Thus for fixed $q,q'$ the count is
$$
 \ll A(q,q')^2/Q^2+Q^2+A^2/Z.
$$
Use $\sum_{q,q'\asymp Q}(q,q')^2\ll Q^3$ by summing over divisors, and $Q^2\le A/Q$.

Suppose then $A^{1/3}\le Q\ll A^{3/5}$, $q\ne q'$ and $Z$ larger than a sufficiently large constant times $A$. Take $H\asymp\min(Q,Z/A)$ with a sufficiently small fixed constant. The Fejér kernel divided by $H$ majorizes up to a fixed factor the indicator of $\|F(a)\|\ll A/Z$, where double bars denote distance to an integer. Its constant and all other Fourier coefficients are $O(1/H)$, with frequencies $|h|\le H$. The constant term costs $O(A/H)$ per pair $q,q'$. We prove the same up to subpowers on average for the other terms.

Use dyadic blocks $|q'-q|\asymp R$ and $h\asymp L$ for positive harmonics. Uniformly on an interval of $a\asymp A$,
$$
        |F'-u^2|\ll RQ/A^2,\qquad |F''|\asymp RQ/A^3 .
$$
These follow directly from $w^2=2a+q-2\sqrt{a(a+q)}$. Fix $\eta_0=C L RQ/A^2$ for a sufficiently large absolute constant, so $\eta_0=o(1)$ since $L\ll Q\ll A^{3/5}$. We use the count
$$
 \#\{q,q',h:\ \|hu^2\|\le\eta\}
                 \ll_\epsilon A^\epsilon L R(1+Q\eta)             \tag{2}
$$
for $\eta\le c\min(1,LR/Q)$ with sufficiently small $c$. The count is restricted to this dyadic block. In particular it applies to $\eta_0$ for large $A$.

Indeed let $k$ be the nearest integer. Then $k\asymp L$, $k\ne h$, $|k-h|\ll LR/Q$ and $|u^2-k/h|\le\eta/L$. Fix $g=(q,q')$, $e=(h,k)$. The first set of squared fractions has spacing $\gg (g/Q)^2$ and the second set spacing $\gg(e/L)^2$ by the nonzero integer cross products. Each fraction occurs once after fixing its gcd. Both lie in an interval about one of length $O(R/Q)$. Their counts are at most constants times $(R/Q)(Q/g)^2$ and $(R/Q)(L/e)^2$, respectively, as $g\ll R$, $e\ll LR/Q$ when nonempty. Count neighbors within $\eta/L$ first from one set and then from the other. The better bound costs
$$
    \ll (R/Q)\left[\frac{\eta}{L}\frac{Q^2 L^2}{g^2e^2}
                         +\min((Q/g)^2,(L/e)^2)\right].
$$
Bound the minimum by $QL/(ge)$ and sum both gcds. This proves (2).

For $\|hu^2\|\le\eta_0$, the second derivative estimate on the $a$ sum gives $O(A^{3/2}/\sqrt{LRQ})$, since $LRQ\ll A^2$. Multiply by (2) and divide by $H Q^2$ for the harmonic coefficient and the average over all $q,q'$. The result, up to subpowers, is at most
$$
             \frac{A^{3/2}}{Q^2\sqrt H}+ Q\sqrt{H/A}\ll A/H .
$$
The two inequalities use $H\ll Q$, $Q^3\ge A$ and $Q^5\ll A^3$. For larger distances in a dyadic block of size $\eta$ the monotone first derivative estimate costs $O(1/\eta)$ per sum. In the range of (2) the resulting average is
$$
               \ll_\epsilon A^\epsilon( A^2/(Q^3 H)+1)
                        \ll_\epsilon A^\epsilon A/H .
$$
Beyond this range use the trivial count $O(LQR)$ and $1/\eta\ll 1+Q/(LR)$, again sufficient. Summing dyadic blocks proves (1).

We also need the elementary variant for lists $(a/A)^\gamma(q/Q)$ with any fixed nonzero real $\gamma$, and positive indices at the same scales. It holds for arbitrary $A,Q\ge1$ with subpowers of $2AQ$. Compare $(a/a')^\gamma$ with $q'/q$ within $O(1/Z)$, fix both gcds and apply the same two-sided count on an interval of constant length. The derivative of the power is bounded away from zero on compact positive intervals. The error is $O(AQ\log(2A)\log(2Q))$ by the same geometric mean.

## The two divisor sums

Write $g=r_2/4$ locally. For any positive integer $d$, nonzero integer $v$, fixed smooth compact band profile $\phi$ supported away from zero, and $0\le\delta\le(3/2-\tau)/4$, we prove
$$
 \left\|\sum_{m=dn}g(n)\phi(m/M)m^{-3/4}
             e(t\sqrt m+v\theta m)\right\|_{L^2(|\mathcal D_{M^{1/2+\delta}}|d\theta)}
                   \ll_\epsilon M^\epsilon d^{-3/4},              \tag{3}
$$
with the same Dirichlet kernel convention as [the earlier estimate](../cassidy_bias_20261231/STRIPS.md#divisor-factors-and-the-target-norm). We prove simultaneously its local-radius form with $e(\theta\sqrt m)$ replacing $e(v\theta m)$ and measure $W_0(\theta M^\delta)M^\delta d\theta$ as [there](../cassidy_bias_20261231/STRIPS.md#an-actual-short-interval-in-radius). We take $M$ large throughout and allow fixed multiples in estimates for lengths.

Use the same divisor split into $a\asymp A\ll B\asymp b$, $AB=M/d$, with smooth weights. Apply Cauchy in $a$ and expand the $b$ sums, writing their difference as $h$. The diagonal costs $O(d^{-3/2})$ in the square. For $h\asymp J$ positive the contribution is bounded by a constant times
$$
 M^\delta d^{-2}(J/J_0)|\mathcal S|,\qquad J_0=B M^{-1/2+\delta},
 \quad
 \mathcal S=\frac1{ABJ}\sum_{a,b,h} W(a,b,h)
      e\!\left(t\sqrt{da}(\sqrt{b+h}-\sqrt b)\right).
$$
Here $J\ll J_0$. Negative $h$ give the conjugate. As in the earlier proof we can take $W$ to be separated in $a$ and $(b,h)$ up to absolutely summable factors. More precisely in the Fejér version a smooth factor of the normalized variables has bounded derivatives, the remaining factor is $(1-|vdah|/P)_+$ for Fejér order $P$ through $4M^{1/2+\delta}$, and all characters are periodic modulo four. For the radius version the Fourier transform weight is smooth at the normalized scales. Derivatives on the support are uniform in the dyadic blocks. The [earlier Fourier separation](../cassidy_bias_20261231/STRIPS.md#divisor-factors-and-the-target-norm) in $a/A$ handles the single bend with a summable majorant. For the longer-variable shift below we may also leave the smooth factors intact and separate just the bent factor.

Put $\xi=\log_M d$, $s=\delta-\xi/2$, $\alpha=\log_M A$, $\beta=\log_M B$. We have $\alpha+\beta=1-\xi$ and $\beta\ge(1-\xi)/2$ up to constant endpoint factors. Trivial bounds suffice if $s\le0$ or $J\ll J_0 M^{-s}$. We seek
$$
                    (J/J_0)|\mathcal S|\ll_\epsilon M^{-s+\epsilon}.
$$
If $3\beta\ge\tau+\delta+6s$, the [third derivative estimate](../cassidy_bias_20261231/STRIPS.md#keeping-both-differences) on $b$ gives this directly. Its parameter $G=|t|\sqrt M J/B$ is between constant multiples of $M^{1+\delta-s}$ and $M^{\tau+\delta}$, and the normalized bound is $O(G^{1/6}B^{-1/2}+G^{-1/6})$.

Otherwise difference with shift length $Q\asymp M^{2s}$, in $a$ or $b$ as specified below. Apply Cauchy outside the shifted variable and average $Q$ translates inside it before expanding the squared modulus, extending sequences by zero. The diagonal costs $O(1/Q)$ and for shifts $q\asymp Q'\le Q$ we retain the **joint** sum over the four indices, multiplied by $O(Q'/Q)$ in the normalized bound for $|\mathcal S|^2$. Triangular weights on $q$ are allowed. All shift lengths fit since $\beta<(\tau+\delta+6s)/3$ and the first and second cases use $2s<\alpha$ and $2s<\beta$, respectively, by the margins below.

For a bilinear phase $Zxy$ with normalized bounded lists and separated weights, write $P_x,P_y$ for the fractions of pairs within $1/Z$ in the lists. The [bin and Parseval estimate](../cassidy_bias_20261231/STRIPS.md#spacing-of-short-differences) gives normalized cost $O(\sqrt{ZP_xP_y})$ for $Z\ge1$. We use its Hilbert space version too. If the weight is a scalar product of vectors attached separately to the two lists, with uniform norms $U,V$, the extra cost is at most $UV$. In the bin proof the matrix $e(mn/Z)$ acts on each component with its scalar operator bound. The squared vector bin norms sum to at most the sum of squared occupancies times the corresponding squared norm bound. The Taylor expansion on bin remainders is unchanged.

## First case, $\beta\le7/12$

Difference in $a$. The phase is $t\sqrt d(\sqrt{a+q}-\sqrt a)(\sqrt{b+h}-\sqrt b)$ and
$$
    Z=|t|d Q' J/\sqrt M .
$$
Both lists obey (1) since $10s\le3\alpha$ and $5(\beta-1/2+\delta)\le3\beta$. Both $Z$ here and its counterpart below are bounded below by a constant, since $G\gg M$ on the remaining range. The joint bound, apart from subpowers and the factor $Q'/Q$, is
$$
     \sqrt{ Z\left(\frac1Z+\frac1{A Q'}\right)
              \left(\frac1Z+\frac1{B J}\right)} .
$$
After squaring and multiplying by $(Q'/Q)^2(J/J_0)^4$ each term is nondecreasing in $Q'$ and $J$. Evaluate at $Q'=Q,J=J_0$ and use the upper exponent $\tau$ for the mixed product. For the decreasing term $1/Z$ use the lower radius exponent one. Writing $j=\beta-1/2+\delta$, $z=\tau+\delta+2s-\alpha$, the requirements are
$$
 1+\delta+2s-\alpha,\quad \alpha+2s,\quad \beta+j,\quad
                  \alpha+2s+\beta+j-z \ \ge\ 4s .
$$
The last margin is $3/2-\tau-4\delta$. The others follow immediately from the indicated domain, as checked below. This proves the desired saving in the first case.

## Second case, $\beta\ge7/12$

Difference in $b$, then center at $c=b+(h+q)/2$. Split into fixed residue classes for $a,2c,h,q$ modulo eight, so that $b$ is integral and any character factor is constant. In the new correlation the two argument lists are $(a,q)$ and $(2c,h)$. Restrictions from the old $b$ support can be included by extending the smooth weight by zero. The exact phase, apart from sign, is
$$
  \frac{t\sqrt{da}\, qh}{4 c^{3/2}}
     \left(1+\frac5{32}\frac{q^2+h^2}{c^2}
           +O(((Q'+J)/B)^4)\right).
$$
This follows by integrating the second derivative of the square root over the two centered segments. The coefficient is $(15/16)/(24/4)=5/32$. The error and any fixed number of its derivatives in the scaled variables have the same bound within the parentheses by Taylor expansion on a compact positive interval. Put
$$
           Z=|t|\sqrt M\,Q'J/B^2 .
$$
At the largest shift sizes its upper exponent is $z=\tau+\delta+2s-\beta$. In this case $Z((Q'+J)/B)^4\ll1$, since $z\le11/12$, $2s-\beta\le-1/3$ and $\delta-1/2\le-3/8$. Thus the exponential of the remainder is a smooth weight with bounded scaled derivatives. Such factors can be separated by Fourier series on a fixed larger box at bounded total cost. The Fejér weight depends only on $a,h$ and its square from the shift can be separated by the same bounded-variation argument as before.

The principal lists, after scaling, are $q\sqrt a$ and $h c^{-3/2}$. They satisfy the elementary powered variant of (1). We retain the two further terms as phases with respective variable products $q^3\sqrt a\cdot h c^{-7/2}$ and $q\sqrt a\cdot h^3 c^{-7/2}$. Their normalized parameters are bounded by constants times
$$
          W_q=1+Z(Q'/B)^2,\qquad W_h=1+Z(J/B)^2.
$$
Each extra phase $e(Wxy)$ with bounded separate variables costs $O(\sqrt W)$ in the vector version, for $W\ge1$. To see this, expand $\chi(x)e(Wxy)$ in Fourier series in $x$ on a fixed larger interval, where $\chi$ is smooth and one on the support. For the $O(W)$ modes in a sufficiently large fixed multiple of the frequency range, the vector of coefficients in $y$ has bounded norm by Parseval and the exponential vector in $x$ has norm $O(\sqrt W)$. Above this range integration by parts gives summable uniform bounds by inverse powers of the frequency, so the tail costs only a constant. Take tensor products for the two phases.

Thus the squared bilinear cost is now, up to subpowers,
$$
         W_q W_h Z\left(\frac1Z+\frac1{A Q'}\right)
                   \left(\frac1Z+\frac1{B J}\right).
$$
Again include $(Q'/Q)^2(J/J_0)^4$ and take the top lengths. The two additional exponents sum to
$$
      w=(\tau+\delta+6s-3\beta)_+
               +(\tau+3\delta+2s-1-\beta)_+ .
$$
We need
$$
    1+\delta+2s-\beta,\quad \alpha+2s,\quad
                     \beta+j,\quad 2\beta+1/2-\tau-\xi
                     \ \ge\ 4s+w .
$$
For the first term use $Z$ at the lower exponent one and the $W$ factors at the upper exponent. The second and last bounds are tight at $\tau=1,\delta=s=1/8,\beta=7/12$. All hold as verified below. This proves (3) and the radius version.

## Margins and transfer

The [rational checker](groupcheck.py) uses the triangle $1\le\tau\le3/2-4\delta$ and $0\le\xi\le2\delta$. All margins are affine or minima of affine functions. It suffices to check the three triangle vertices and the two endpoints in $\xi$. In case one take $(1-\xi)/2\le\beta\le7/12$. In case two use $7/12\le\beta\le(\tau+\delta+6s)/3$. For a decreasing linear part one may use the upper bound on $\beta$ and evaluate $w$ at $7/12$, except that for $\alpha+2s$ take both endpoints directly. At the upper endpoint $w=0$ because $2\tau/3+8\delta/3\le1$. The other margins are smallest at $7/12$. If the case-two interval is empty there is nothing to check. The [output](groupcheck.out) also records 280 finite probes of (1). Run `python3 -B groupcheck.py | diff -u groupcheck.out -` here. For each dyadic $16\le A\le256$, each integer $Q^5\le A^3$ and $Z\in\{A,AQ,A^2,(AQ)^2\}$, the count is bounded above by rounding both roots down on a $10^{-21}$ grid and allowing two grid units of slack.

The [integer transfer](../cassidy_bias_20261231/CELLS.md#give-each-harmonic-its-actual-interval) applies with this enlarged $\delta$. At harmonic $k$ with $z=\log_M|k|\le\delta$, one has $\tau+z+4(\delta-z)\le3/2$, and higher harmonics already span a radius interval of order one. The [packet and radial concentration proof](../cassidy_bias_20261231/PACKETS.md) uses only (3), its radius version and the Euler costs at the original location. Hence the same enlarged $\delta$ works there. In particular a positive cap exponent $\sigma$ would force the spectator probability to concentrate on a set occupying only $X^{-2\sigma+o(1)}$ of each enlarged-resolution test interval, where $X$ here denotes the cap bound. These narrower radius intervals continue to leave open uniform overlap.
