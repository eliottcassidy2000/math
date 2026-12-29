# How many exceptional chains would a failure of Hardy force?

**PROVED reduction and ordinary concentration.** We choose a single
growing depth from the two angular tests alone. For this choice the
mean square along a chain approaches a positive constant in $L^2$
over roots whose **every** depth is a shared return. Hardy's
conjecture is equivalent to a high-moment bound on just the rare
remainder, or to a weaker counting requirement than eventual absence.
Both requirements remain **OPEN**.

The [signed pair theorem](torus-hardy-pairs.md) transfers both
the exceptional count criterion and all moment growth exponents
to distinct pairs of shell labels at the very same roots.
The [one-sided recovery theorem](torus-hardy-window.md) uses only
nearby shared readings and can omit the peak itself.

## An adaptive choice of depth that preserves every power-sized peak

Use [the normalized disk error and both turns](torus-hardy-moments.md#setup-and-main-estimates).
On $I=(J,2J]\cap\mathbb Z$ let
$$
  R=(\delta J)^{2/3},\quad W=\lceil\exp(\sqrt{\log R}/64)\rceil,\qquad
  D_l=\{j\in I:8000^s j\text{ passes both gates for }0\le s<l\}.
$$
Choose the largest $1\le L\le\lfloor\sqrt{\log R}\rfloor$ for which
**every** window of $W$ consecutive indices in $I$ meets $D_L$.
Use $D=D_L$. This choice only examines angles. For large $J$ it
exists, and $L\to\infty$. In fact for each fixed $l$, the test
contains a relatively open neighborhood of zero in the closed
rotation group. Translates of this neighborhood by nonnegative
backward iterates cover the group, since the forward orbit from
any point is dense. Take a finite subcover. Thus every fixed $l$
eventually qualifies. We use no rate for this compactness argument.

There are at least $\lfloor J/W\rfloor$ qualifying roots, by using
disjoint windows. By [(7) of the moment proof](torus-hardy-moments.md#why-angular-selection-preserves-even-a-divergent-moment),
$$
  0\le\max_I |Y_j|-\max_D |Y_j|
     \le W\exp(10\log R/\log\log R)=R^{o(1)}.                        \tag{1}
$$
The adaptive test retains the size of every power-sized maximum.
A general prescribed length in the
[all-depth distribution theorem](torus-hardy-shared-chain.md)
need not come with such a gap guarantee.

For $j\in D$ use the nonnegative statistic
$$
     V_j=\frac1L\sum_{s=0}^{L-1}|Y_{8000^s j}|^2,\qquad
     v=\frac1{2\pi^2}\sum_{n\ge1}\frac{b(n)^2}{n^{3/2}}.
$$
It retains the initial error regardless of cancellation in the
[Gaussian sum](torus-hardy-chain.md). All indices encountered
are at most $2J\cdot8000^{L-1}=J^{1+o(1)}$.

## The surviving ordinary and growing moments

For the actual disk,
$$
     \mathbb E_D |V_j-v|^2=o(1).                                    \tag{2}
$$
Take the specific set $B_J$ in
[the common deletion proof](torus-hardy-moments.md#growing-orders-with-one-common-deletion)
with, say, $\sigma=1/10$. Thus a root is exceptional if at some
tested depth $400^s\le R^{1/10}$ the normalized disk filter differs
from its truncated phase sum by more than $M^{-1/16}$, where
$M=\lfloor\exp(\sqrt{\log R})\rfloor$. This range includes the
whole adaptive chain for all sufficiently large $J$. Put $B=D\cap B_J$.
Then $|B|/|D|\ll\exp(-\sqrt{\log R}/5)$ and, uniformly for integers
$1\le k\le\lfloor(\log_2\log R)/10\rfloor$,
$$
    \left(\mathbb E_D[\mathbf1_{j\notin B} V_j^k]\right)^{1/(2k)}
                   \ll_\epsilon k^{1/4+\epsilon}.                   \tag{3}
$$

To verify (3), the [interval expansion](torus-hardy-shared-chain.md#selecting-a-shrinking-union-of-angular-intervals)
on the prefix through $2J$, restricted to $I$, has coefficient
sum $R^{o(1)}$. Its intervals may shorten the sum in the second
derivative test, still with denominator $J$. Hence the proof of
[(9) for individual depths](torus-hardy-moments.md#growing-orders-with-one-common-deletion)
gives
$$
  \mathbb E_D |S_{s,M}(j)|^{2k}=\mathbb E|S_M^*|^{2k}+O(R^{-1/2+o(1)})
$$
since $J/|D|\ll W=R^{o(1)}$. This is valid even when the selected
length varies with $J$. Outside $B$ the norm comparison costs
at most $M^{-1/16}$. Apply Jensen to the average of squares, then
use the phase norm estimate (8) in that proof. The size of $B$
follows by dividing its original bound by the density of $D$.

For (2) use the larger cutoff $M'=\lfloor R^{1/100000}\rfloor$.
The [power-cutoff argument](torus-hardy-shared-chain.md#keeping-all-terms-at-fixed-orders)
gives uniformly for $s<L$
$$
       \|Y_{8000^s j}-S_{s,M'}(j)\|_{4,D}=o(1),\qquad
       \|Y_{8000^s j}\|_{4,D}+\|S_{s,M'}(j)\|_{4,D}=O(1).
$$
Indeed the same density and dilation losses are subpower, so
interpolate the power-saving second moment with the peak bound
exactly as there. By Hölder the substitution costs $o(1)$ in
$L^2(D)$ for the average of squares. For the substituted statistic
the first and second moments transfer to the phase model by the
same expansion at orders two and four. The mixed powers have at
most four radicals with multipliers at most $400^L=R^{o(1)}$,
so the direct algebraic norm and coefficient bounds used at order
12 suffice uniformly for all pairs of depths.
In the model the cutoff can again be removed in $L^4$ by (8).

Finally $L^{-1}\sum_{s<L}|S(T^s U)|^2\to v$ in $L^2$. Approximate
$S$ in $L^4$ by a bounded function of finitely many base-400 digits
in finitely many coordinates, first truncating the harmonics.
The squares change by arbitrarily little in $L^2$, uniformly in
$L$. For a fixed approximation, disjoint digit windows are
independent, so only $O(L)$ pairs contribute to the variance
of the unnormalized sum. This proves (2).

The [coefficient recovery theorem](torus-hardy-recovery.md)
uses the signed readings on this same $D$. Its rigidity conclusion
excludes certain edits that the estimates (2) and (3) permit.

## Two equivalent targets for the rare roots

Set $k=\lfloor(\log_2\log R)/10\rfloor$. Each of the following
is **equivalent** to Hardy's circle conjecture.

* For every $\epsilon>0$,
  $$
       \boxed{\left(\frac1{|D|}\sum_{j\in B} V_j^k\right)^{1/(2k)}
                   \ll_\epsilon R^\epsilon.}                        \tag{4}
  $$
* For every $\epsilon>0$ and every sufficiently large block,
  $$
       \boxed{\#\{j\in B:\sqrt{V_j}>R^\epsilon\}\le R^\epsilon.}     \tag{5}
  $$

Hardy gives both statements since all the sampled arguments are
$R^{2+o(1)}$. Conversely (4) and (3) bound $\max_D |Y_j|$ at a
cost of at most $\sqrt L\,|D|^{1/(2k)}=R^{o(1)}$. Use (1) and
the [pointwise criterion](torus-hardy-grid.md#addition-in-the-sampling-coordinate).

For (5), if Hardy fails then for some $0<\eta<1/2$ there are
arbitrarily late blocks with $\max_I |Y_j|\ge R^\eta$.
The adjacent change bound used in (1) leaves
$\ge R^{\eta-o(1)}$ consecutive indices with
$|Y_j|\ge R^\eta/2$, taking the longer side of the maximizing
index. Partition into disjoint windows of length $W$. There are
still $\ge R^{\eta-o(1)}$ **distinct** roots in $D$ with
$\sqrt{V_j}\ge R^\eta/(2\sqrt L)$. All of them are in $B$,
because off $B$ the elementary absolute bound on each truncated
sum is $O(M^{1/4})=R^{o(1)}$. Taking $\epsilon=\eta/2$
contradicts (5).

The quantitative gap is explicit. The [root peak count](torus-hardy-peaks.md)
at height $R^\epsilon$ contains a term of order
$R^{1/2-2\epsilon+o(1)}$ even before summing over depths, together
with the other large-value term. Neither reaches (5) for small
$\epsilon$. The [shell countermodel](torus-hardy-shells.md) also
explains why the ordinary moments and fixed local scaling rules
leave room for an entire short interval of exceptional roots.
