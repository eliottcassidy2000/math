# Moving the second difference across both divisors

**PROVED with the cited inputs.** For the same smooth disk band, sharp band and oscillation parameter $F=t\sqrt M$ as in [CAP](CAP.md#the-longer-divisor-variable), $1/2\le M\ll t$, $t\ge1$,
$$
             |S_M(t)|+|U_M(t)|\ll_\epsilon
                    (2F)^{\alpha+\epsilon},\qquad
             \boxed{\alpha=1188/11765=0.1009774755\ldots}.
$$
This improves the [four-difference estimate](../../../research/torus-hardy-divisor-shifts.md) $162/1603$. The exponent refers to the joint parameter $F$. The pointwise circle conjecture is **OPEN**.

The earlier four-difference upper bound was tight at equal divisor lengths. The second difference can borrow one power of the desired saving from the longer axis and spend it on the shorter. To make this work one must treat large changes of direction after **two** differences and small changes after **four**. In the resulting bound the limiting case moves off balance.

## The range and the two boxes

Retain the [smooth dyadic factorization and progression split](../../../research/torus-hardy-divisor-shifts.md#locating-the-narrow-range) of $r_2$ into two divisors of lengths $A\asymp F^a$, $B\asymp F^b$ with
$$
 M=F^m,\quad a=m/2-u,\quad b=m/2+u,\qquad u\ge0.
$$
Harmless fixed factors in lengths are suppressed. We seek $O_\epsilon(F^\epsilon/D)$ after division by $AB$ and extraction of the band weight $M^{-3/4}$, where
$$
   d=m/4-\alpha,\quad D=F^d,\quad
   m_0=402/905,\quad \sigma=428/237 .
$$
The absolute bound and the [disk convolution estimate](CAP.md#the-longer-divisor-variable) suffice for $m\le4\alpha$ and $m\ge m_0$, since $(27/208)(1-m_0/2)=\alpha$. Assume $4\alpha<m<m_0$. Bounded $D$ is trivial.

For $u\ge\sigma d$ use [Heath-Brown, Theorem 1](https://arxiv.org/pdf/1601.04493#page=3) at order five on the longer divisor. As in [CAP](CAP.md#the-longer-divisor-variable) the derivative has constant sign and magnitude comparable to $F B^{-5}$. The normalized bound up to $F^\epsilon$ is
$$
        (F B^{-5})^{1/20}+ B^{-1/20}+ F^{-1/50}.
$$
The conditions $5b-1\ge20d$, $b\ge20d$, $1/50\ge d$ hold at $u=\sigma d$ by the two endpoints in $m$ and improve or persist for larger $u$.

For $0\le u\le\sigma d$, use the [same four steps](../../../research/torus-hardy-divisor-shifts.md#the-four-steps) on fixed progressions modulo four, except that the second box depends on $u$. The table gives side lengths in the original variables. A dash keeps that coordinate fixed.

| Difference | Short axis | Long axis |
|---|---:|---:|
| 1 | — | $D^2$ |
| 2 if $0\le u\le d/2$ | $DF^{-u}$ | $D^3 F^u$ |
| 2 if $d/2<u\le\sigma d$ | — | $D^4$ |
| 3 | $D^4 F^{-u}$ | $D^4 F^u$ |
| 4 | $D^8 F^{-u}$ | $D^8 F^u$ |

All nontrivial sides are at least a positive power of $D$, and all are small compared with the corresponding divisor length. Round within constant factors on the progressions. Volumes remain $D^2,D^4,D^8,D^{16}$, so each zero shift costs the desired diagonal allowance. We normalize averages by the full volumes even when restricting directions. Put $x,y$ for the coordinates divided by $A,B$ respectively. Directions and lengths below refer to these scaled coordinates.

## Treating the exceptional second shifts immediately

When the second box uses both axes, write its scaled vector as $(s,t')$. Set aside the shifts with $|s|>\delta |t'|$, for a sufficiently small fixed $\delta>0$. Both components are then $O_\delta(D/\sqrt M)$, so their fraction is $O_\delta(D^{-2})$. We claim the average absolute twice-differenced correlation over these shifts and the first shifts, with the full denominators, is $O_\epsilon(F^\epsilon D^{-4})$.

Take nonzero first and second shifts with scaled lengths respectively of order $\rho D^2/B$ and $\tau D/\sqrt M$, where $\rho,\tau$ run over dyadic scales bounded above by constants. Their normalized mass is $O_\delta(\rho\tau D^{-2})$. For the second vector count in the rectangle with sides of order $\tau DF^{-u},\tau DF^u$ in lattice units. The longer side is at least a fixed constant if any nonzero vector occurs. Bounding the shorter count by $O(DF^{-u})$ gives the claim even on the axes.

The phase parameter is comparable to
$$
         W=F^{w_b}\rho\tau,\qquad w_b=1-m-u+3d .
$$
After division by this parameter, the phase is up to bounded nonzero factors the average along two shift segments of
$$
       p x^{-1/2}y^{-1/2}-q x^{1/2}y^{-3/2},\qquad p^2+q^2=1,
$$
by applying a $y$ derivative and the second directional derivative to $\sqrt{xy}$. At every point one of the two pure fourth derivatives has magnitude bounded below. Indeed, with $[z]_4=z(z-1)(z-2)(z-3)$, the coefficient matrix up to invertible row and column scalings is
$$
 \begin{pmatrix}
 [-1/2]_4 &[1/2]_4\\
 [-1/2]_4 &[-3/2]_4
 \end{pmatrix},\qquad\det=1575/4 .
$$
The support is compact inside the positive quadrant. Both segment lengths tend uniformly to zero, so the same lower bound up to fixed factors holds for the averaged model. A bounded number of small rectangular patches suffice by uniform continuity.

Along the good axis of length $N\asymp A$ or $B$, use the [elementary fourth derivative estimate](../cassidy_six_20261229/SITES.md#2-a-short-reciprocal-estimate) on the relevant progression. The normalized cost is
$$
               \ll W^{1/14}N^{-2/7}+ W^{-1/14}N^{1/28}.
$$
For clarity, if $W\le\sqrt N$ or $W\ge N^4$ this follows trivially. Otherwise difference with length $(N^4/W)^{1/7}$ and use the third derivative test with parameter $G\asymp W h/N$ at shift $h$. The normalized estimate $G^{1/6}N^{-1/2}+G^{-1/6}$ follows by a shift of length $N/G^{1/3}$ and the second derivative estimate for $1<G<N^3$, and holds trivially outside. The derivative comparisons for the differences follow by integration inside each patch. Summing over shifts and taking the square root gives the claimed bound. Partial summation absorbs the smooth amplitude.

At $\rho=\tau=1$ both terms are $O(D^{-2})$ since
$$
                  4a-w_b\ge28d,\qquad 2w_b-b\ge56d
$$
on this triangle. The shell losses are at most $(\rho\tau)^{-1/14}$ for small shells, so the mass bound proves the claim. This consumes the entire exceptional part before the next squaring.

## Stability for the remaining directions

The normalized direction of the second step is now within $O(\delta)$ of the $y$ axis up to sign. Its upper length scale is $D^3/\sqrt M$ in the mixed box and $D^4/B$ otherwise. With the other three lengths unchanged, the parameter at full scales after four steps is $W_0=F^w$ where
$$
             w=1-2m+18d-
             \begin{cases}d+u&u\le d/2,\\2u&u>d/2.\end{cases}
$$
The largest scaled shift has size $O(D^8/\sqrt M)$. Centering all differences as in the four-step proof puts an error of size $O(W_0 D^{16}/M)=O(1)$ in the smooth amplitude, including any fixed number of derivatives. This uses the first margin below.

Here are the details ensuring the [angular and frequency estimates](../../../research/torus-hardy-divisor-shifts.md#angular-sublevels) still apply. The normalized model is homogeneous, $H=y^{-3} f(v)$, $v=x/y$, now with $f(v)=v^{-5/2}P_3(v)$ for a polynomial of degree at most three. It is linear in the final unit direction. Up to a fixed normalization the family is uniformly close in every fixed smooth norm on the compact ratio interval to the earlier family (4), as are its derivatives in the last angle. Enlarge the ratio interval slightly first.

* A Hessian entry remains bounded away from zero somewhere among the three entries at **each** point. For $Q=v^5(12ff''-16(f')^2)$ the lower bound on $|Q|+|Q'|+|Q''|$ persists. The sublevel length at height $\eta$ remains $O(\sqrt\eta)$.
* The discriminant $\Delta$ of $Q$ as a binary quadratic in the last direction retains $|\Delta|+|\partial_v\Delta|\gg1$ by (6) there, including the axis directions for the third step. Its absolute inverse square root is uniformly integrable. Thus the last-angle mean sublevel length is $O(\eta)$. All algebraic interval and variation arguments still apply since clearing extra powers of positive $v$ keeps the degrees bounded.
* For the possible zero frequency one needs last angles for which $|f|+|f'|\ll\eta$ somewhere. At an unperturbed common zero $f''\ne0$. Also $\partial_{\theta_4} f\ne0$, since the coefficients of the last direction are proportional to $a_3+3b_3v$ and $3a_3v-15b_3v^2$, never both zero for a unit third direction $(a_3,b_3)$. Consequently $(v,\theta_4)\mapsto(f,f')$ has invertible derivative at every common zero. Compactness gives finitely many local inverse patches with uniform Lipschitz constants, also for small perturbations of the parameters. Outside these patches the sum of magnitudes has a positive lower bound. The possible angles are covered by boundedly many arcs of total length $O(\eta)$.

The first three normalized shell masses are each $O(\tau)$ at relative length $\tau$. For the mixed second box the longer side in lattice units is $D^3F^u$ and its scaled length dominates the other one. Count that coordinate at relative length $\tau$ and allow the full shorter side, using exclusion of zero as above. The fourth box is unchanged. The [stationary-frequency and direction average](../../../research/torus-hardy-divisor-shifts.md#counting-stationary-frequencies) therefore gives precisely (10) there, up to logarithms, with the new $W_0$ and $U=D^8 F^{-u}$,
$$
          W_0/M + W_0^{1/6}/A + W_0^{-5/6}
                   + W_0^{1/3}/(AU) + W_0^{-1/2}/U .
$$
For $h=8d-u$ its margins against $D^{-16}$ are
$$
       m-w-16d,\quad a-w/6-16d,\quad 5w/6-16d,\quad
       a+h-w/3-16d,\quad w/2+h-16d .
$$
The respective minima are $1/4706,0,619/11765,231/11765,347/11765$. All tests are affine on each closed triangle, using the appropriate schedule at the shared boundary. Thus the average terminal cost fits. Two applications of Cauchy and the shift bounds reduce this to $O_\epsilon(F^\epsilon D^{-4})$ for the remaining second correlations. Add the exceptional part and take the two earlier square roots. This proves the smooth estimate. The same [sharp transfer](../../../research/torus-hardy-divisor-shifts.md#the-displaced-and-original-binary-readings) proves the assertion for $U_M$.

## The new bottleneck and the signed consequences

At $m=m_0$, $u=0$, the original pure second step would fail the first margin. The mixed step makes it strictly positive. The equality of the **second** margin and the long-variable fifth derivative threshold now occurs at $m=m_0$, $u=\sigma d_0$, $d_0=m_0/4-\alpha=237/23530$. Equivalently $u=1/5+4d_0-m_0/2$ and $7m_0-9/5=130d_0$. This is an equality of upper bounds. It gives no lower bound on a disk peak.

By [the growing moment comparison](../../../research/torus-hardy-divisor-shifts.md#checking-the-saving-and-transferring-it-to-the-growing-moment), the limsup for the single growing integral is at most $\alpha$. The excess at fixed order ten above exponent one in that argument becomes $\alpha(10-262/27)=352/11765$, still larger than $2(1-\rho)$. The [two sign estimates](BITS.md) become
$$
       |\widetilde D_i(h)|\le X^{1/4}F^{1188/11765+o(1)},\qquad
       |D_i(h)|\le X^{1/4}F^{2376/23293+o(1)} .
$$
Indeed the displaced estimate uses the smooth exponent directly. For the original sign use the [same harmonic cutoff](../../../research/torus-hardy-divisor-shifts.md#the-displaced-and-original-binary-readings) with $M_*=F^{m_0/(1-d_0)}$ and $K\asymp F^{d_0/(1-d_0)}\max(1,M/M_*)^{3/8}$. The three powers agree there at exponent $\alpha/(1-d_0)$. The signs are on private prime lists and the same probability-one and table quantifiers apply. The desired exponents are zero.

**FINITE-EXACT.** Run `python3 -B turncap.py | diff -u turncap.out -` in this directory. The [script](turncap.py) checks the determinant and all affine margins at the vertices, and records the failing pure shift and two tight inequalities in [the output](turncap.out).
