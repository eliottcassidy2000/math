# A summable critical bound on Collatz phase representatives, with a finite clock

For the shortcut $T(x)=x/2$ on even positive integers and $(3x+1)/2$ on odd ones, write $k_t(x)$ for the number of odd steps through time $t$. Two starts meet **in balance** by time $t$ if
$$T^t x=T^t y,\qquad k_t(x)=k_t(y).$$
A balanced meeting persists, so this tests all earlier times as well.

**Theorem.** Put $\alpha=\log_3 2$ and $\theta=H_2(\alpha)=0.949955527\ldots$, with $H_2$ binary entropy in bits. For an interval of length $X\ge2$ anywhere on the positive axis, put $n=\lceil\log_2 X\rceil$. Within
$$t=2n\lceil\log_2(n+1)\rceil$$
shortcut steps, the number of different pairs $(T^t x,k_t(x))$ from that interval is
$$O\left(\frac{X^\theta}{(1+\log X)^{3/2}}\right).$$
There is no orbit assumption. Equivalently this bounds the size of any family without balanced meetings up to that horizon. In particular the bound applies simultaneously to one representative per odd-offset phase in **every** escaping component, with no forward closure of the selection and no need to follow the canonical minimizer from one phase to the next.

## Critical sums

Across all escaping components choose one positive integer $y_{C,b}$ per represented odd-offset phase, for instance the least odd unit attaining the phase minimum. Here phases increase by one at every odd shortcut and are unchanged on halving. The labels are consistent because a nonrepeating forward component has no cycles and any two forward paths in it coalesce. If two selected sites ever meet in balance, they have the same component and same initial phase, hence are the same selection.

Therefore for **any** such representatives
$$
\sum_{C,b} y_{C,b}^{-\theta}<\infty.
$$
Indeed dyadic shells contribute $O((1+j)^{-3/2})$ at scale $2^j$. The same holds for any assigned scores $S_{C,b}\ge y_{C,b}$, in particular the usual initial value times the product of $1+1/(3x)$ over the forward odd sites. The critical reciprocal at exponent **one** thus converges with room to spare, including on any collection of large-gap separators. More precisely for $Y\ge2$,
$$
\sum_{S_{C,b}\ge Y} S_{C,b}^{-1}
\ll Y^{\theta-1}(1+\log Y)^{-3/2},
$$
by summing over dyadic **score** shells, using the bound for representatives up to twice the score scale. Likewise one may select one start per distinct score in a component since balanced meetings give identical scores. This does not bound the sum over all starts with multiplicity.

## The inherited estimate and the change of quantifiers

The [symmetric curved ballot argument](https://github.com/eliottcassidy2000/math/blob/78df8855c0d2db1cb13cfe783819ab46fd3a6f21/research/collatz-symmetric-curved-ballot-no-loglog-loss.md) treated a forward-closed set on which the map is injective. Its word count is reused below. The new point is to feed a bounded-time packing problem back into itself. Unlike a [single-horizon word quota](https://github.com/eliottcassidy2000/math/blob/4d893302d99fceb1443796512be0ac109ddca9b4/research/collatz-balanced-rank-all-prefix-capacity-and-sharp-logarithm.md), this uses the **physical heights** of the next inputs. The [maximizing-set discussion](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L717-L804) illustrates why removing closure matters: a phase-by-phase selection need not itself be one maximizing orbit.

Fix an ambient $n\ge1$. For $1\le L\le2^n$ let $F_b(L)$ be the largest packing in a translated interval of length $L$, with no balanced meeting between distinct members by time $bn$. Use closed intervals if desired. For any fixed $j\le n$ and odd count $a$, the cohort with $k_j=a$ has distinct images which are again a packing for $(b-1)n$ steps: a later balanced meeting of the images would give one of the original starts. In particular each such cohort is charged separately, even for different stopping times. Its images lie in an interval of length at most
$$L\,3^a/2^j+(3/2)^j.$$
Indeed the additive term in the affine map starts at zero and is multiplied by at most $3/2$ and increased by at most $1/2$ per step. This proof also works for the negative-sign shortcut, using the corresponding negative range of carries.

### Stage 1: remove the exponent loss

Take $q=\lfloor\log_2 L\rfloor$ and $s=a-\alpha q$. A parity word through $q$ specifies one residue modulo $2^q$ by division by two with an odd numerator slope, and hence at most three starts in the interval. Under independent Bernoulli$(\alpha)$ letters the probability per such word is $2^{-\theta q}e^{\lambda s}$, where $\lambda=\log(\alpha/(1-\alpha))>0$ (natural logs for $\lambda$ and exponentials). Thus all words with $s\ge-v$ cost $O(L^\theta e^{\lambda v})$.

Suppose $F_{b-1}(L)\le A L^\beta$ uniformly, $\theta\le\beta\le1$, $A\ge1$. Choose
$$v=2+\frac{\beta-\theta}{\lambda+\beta\log 3}\log L.$$
For $s<-v$ the images lie in shorter intervals for large $L$. Put $\gamma=\log_2(3/2)$. Charging by odd count and using subadditivity of the power $\beta$ gives a bound
$$O\left(A\big[L^\beta 3^{-\beta v}+(q+1)L^{\gamma\beta}\big]\right).$$
This uses a geometric series over the unit-spaced $s$. Since $\gamma<\theta$, combining both estimates proves
$$F_b(L)\le C A L^{\theta+(\beta-\theta)/2},$$
because $\lambda/(\lambda+\beta\log3)<1/2$. Bounded $L$ is absorbed by increasing the absolute $C$. In fact the constant can be kept uniform over the iterations: replace the initial 2 in $v$ by a fixed large $d$ so the coefficient of $A$ from the geometric series is below $1/4$; then fix $L_0$ large enough to make the carry contribution below $A L^\theta/4$ for $L\ge L_0$. The high-word cost is independent of $A$. Choose $A$ once to absorb twice this coefficient, the trivial $F_0(L)\le 2L$, and all $L\le L_0$.

Starting from $\beta=1$, after $b_0=\lceil\log_2(n+1)\rceil$ rounds this gives $F_{b_0}(L)\ll L^\theta$ uniformly up to $2^n$.

### Stage 2: recover the summable logarithm

Set $\phi(L)=L^\theta/(1+\log L)^{3/2}$ and $M_b=\sup_{1\le L\le2^n} F_b(L)/\phi(L)$. The preceding stage gives $M_{b_0}\ll(n+1)^{3/2}$. We show
$$M_b\le C_0+\tfrac14 M_{b-1}.$$

Stop a word as soon as $1\le j\le q$ has
$$k_j-\alpha j\le-D-2\log_3(1+\min(j,q-j))$$
for a large fixed $D$. With $m=\min(j,q-j)$ and $i\ge0$ the odd-count deficit below the greatest integer allowed by this inequality, the image width is at most
$$U+L^\gamma,\qquad U=L3^{-D-i}(1+m)^{-2}.$$
Use the packing estimate at level $b-1$. For $\gamma<\eta<1$, the cohorts with $U<L^\eta$ have aggregate cost $O((q+1)^2 M_{b-1} L^{\eta\theta})=o(M_{b-1}\phi(L))$. For the other cohorts the ratio $\phi(U+L^\gamma)/\phi(L)$ is at most $2^\theta\eta^{-3/2}(U/L)^\theta$. The sum of these latter factors is bounded by
$$2^{1+\theta}\eta^{-3/2}3^{-D\theta}\sum_{m\ge0}(1+m)^{-2\theta}\sum_{i\ge0}3^{-i\theta}.$$
Make it below $1/8$ by choosing $D$ first, then absorb small widths at cost $1/8$ for all sufficiently large $L$. These bounds use only widths below $L$; small $L$ itself costs an absolute constant.

Unstopped words cost $O_D(\phi(L))$ by the linked curved ballot estimate. Explicitly, under the Bernoulli tilt, condition on a proposed end displacement $s>-D$. The first third must survive the logarithmic lower barrier at cost $O_D(q^{-1/2})$, and the reversed, sign-changed last third at cost $O_D((1+D+s)q^{-1/2})$. These are independent *necessary events* on disjoint blocks, not conditioned bridge probabilities. With those blocks fixed, the middle sum must hit one point, costing $O(q^{-1/2})$. Sum over the proposed endpoints with weight $2^{\theta q}e^{-\lambda s}$ and use the bounded representatives per word. This proves the recurrence.

After $b_0$ more rounds $4^{-b_0}M_{b_0}=O(1)$, proving the theorem. The result does **not** force different phases to join, rule out escape, or show that any orbit reaches one.
