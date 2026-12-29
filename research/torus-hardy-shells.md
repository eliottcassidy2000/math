# A one-band test and an obstruction preserving the first four primes

**PROVED.** One macroscopic band of neighboring shell widths suffices
for a log-free test of Hardy's bound on the shared tournament returns.
There is an obstruction to raising the known moments by local scaling
alone. It preserves the **exact** action of $2,3,5,7$ at all depths,
including every composed dilation by $80$ and $2000$.

**OPEN.** The countermodel changes the multiplicities of some
representable shells. It leaves the actual Gauss problem open.

## One band, one-sided, without a logarithmic loss

Use the [shared returns](torus-hardy-grid.md#a-thinner-test-using-both-turns)
at $x_j=(\delta j)^{4/3}$ with $\delta=1-\rho$, and write
$P(x)=N(x)-\pi x$ for the ordinary closed disk discrepancy. The
accepted arguments have gaps $O(X^{1/4})$ near $X$ by the rotation
argument. The [first mean](../05-knowledge/results/cassidy_tournament_20261229/BLOCKS.md#an-unconditional-first-mean)
gives $\int_0^T P(t)\,dt=O(T^{3/4})$. Take $H=\delta\sqrt X$,
$y\in[X,2X]$ and
$$
 b_h(F;y)=2F(y)-F(y-h)-F(y+h).
$$
Write $\mathbb E_h$ for uniform averaging over $[H,2H]$.
A change of variable gives
$$
 \mathbb E_h b_h(N;y)=2P(y)+O_\delta(X^{1/4}),\qquad
 \mathbb E_h b_h(N;y+h)=-P(y)+O_\delta(X^{1/4}).
$$
All terms varying with $h$ are averages of $P$ over intervals
of length $H$ or $2H$. Hence
$$
 |P(y)|\le O_\delta(X^{1/4})+
 \mathbb E_h\left(\tfrac12[b_h(N;y)]_+
                           +[b_h(N;y+h)]_+\right).
$$
The same proof works with a uniform discrete mesh of shifts in this
band of spacing at most $X^{1/4}$. Indeed the discrepancy sample mean
is bracketed by the two means on the cells immediately to the left
and right, up to $\pi$ times the mesh, or twice this for $2h$.
The two tiled intervals have length comparable to $H$.

In particular a bound $O_\epsilon(X^{1/4+\epsilon})$ on this
nonnegative average at every accepted $y=x_j$ through each dyadic
interval is equivalent to Hardy, by monotonicity of $N$ between
samples. The [aligned-grid logarithm](../05-knowledge/results/cassidy_tournament_20261229/BLOCKS_SHARP.md#why-the-logarithm-can-be-necessary)
is avoided here by testing more shifts. The energy of these
averages for unbounded orders still needs control.

## A countermodel for any fixed list of moments

Fix $p\ge2$ and
$$
 0<\eta<\min(1/64,1/(8p)),\qquad
 \beta=1/4+\eta,\qquad \gamma=7/16 .
$$
We construct a single nondecreasing integer count
$\widetilde N(x)=1+\sum_{1\le n\le x}\widetilde r(n)$ depending
on $p,\eta$. Put $B(x)=\widetilde N(x)-N(x)$. It has the following
properties.

* $\widetilde r(n)>0$ exactly when $r_2(n)>0$,
  $r_2(n)/2\le\widetilde r(n)\le 3r_2(n)/2$ and
  $\widetilde r(n)\equiv r_2(n)\pmod8$. It agrees with $r_2$ on
  squares and twice squares. All local identities at the first four
  primes are unchanged. More precisely for $(m,210)=1$,
  $$
  \widetilde r(2^a5^b3^c7^d m)
      =(b+1)[2\mid c][2\mid d]\,\widetilde r(m)
  $$
  for all nonnegative exponents.
* $\int_0^T |B(t)|\,dt=o(T^{3/4})$. Thus the first mean survives.
* On $J<j\le2J$ and on the shared returns there, the normalized
  $B(x_j)/x_j^{1/4}$ tends to zero in averaged $L^p$.
  This holds simultaneously for every fixed finite set of positive
  dilations of $x_j$ and every fixed linear combination. In
  particular the [joint law](torus-hardy-grid.md#joint-law-on-the-accepted-indices)
  and any existing bounded moment asymptotics through order $p$ survive.
* On the dyadic center and width grid $\mathcal I_X$ of
  [the shell energies](../05-knowledge/results/cassidy_tournament_20261229/ENERGY.md),
  for every $2\le q\le p$,
  $$
    \sum_{(h,y)\in\mathcal I_X}
      \left|b_h(B;y)/X^{1/4}\right|^q=o(X^{1/2}).
  $$
  Taking positive parts of the original and perturbed readings
  cannot enlarge their difference.
* Nevertheless on infinitely many shared returns $y=x_j$,
  $$
     \left|L\widetilde N(y)\right|\gg y^{1/4+\eta},\qquad
     LF(y)=F(y)-F(80y)/80-F(2000y)/2000+F(160000y)/160000.
  $$
  Thus the pointwise criterion fails in this model.

The quantifier is a different model for each finite $p$.
The model preserves the action of the four marked primes on every
shell. It does not impose all-prime multiplicativity, nor does it
claim to realize a new unweighted planar lattice.

## Where the free corrections can go

Call an integer $m$ eligible if $m=13k$ with
$(k,2\cdot3\cdot5\cdot7\cdot13)=1$ and $k$ a nonsquare sum of two
squares. Then $r_2(k)$ is a positive multiple of eight by the
sign and permutation action, since $k$ is odd and nonsquare.
Gaussian factorization gives $r_2(m)=2r_2(k)\ge16$.
An edit of either sign by eight at an eligible integer is legal.
The exponent of 13 remains one after multiplication by any product
of $2,3,5,7$.

Two abundances will be useful.

1. Throughout $[6X/5,9X/5]$ there are $\gg_\epsilon X^{1-\epsilon}$
   eligible integers. Count integral $(a,b)$ in the annulus for
   $13(a^2+b^2)$ with $a\equiv1$, $b\equiv0$ modulo $2730$.
   There are $\gg X$ by the area estimate on this fixed residue
   class. Each $k$ has $\ll_\epsilon X^\epsilon$ representations,
   and removing the square values costs $O(\sqrt X)$ distinct values.
2. In **every** $[t,t+t^\gamma]$ there are
   $\gg_\epsilon t^{3/8-\epsilon}$ eligible integers. Fix a small
   positive constant $c$. Use the same residue class with
   $ct^{3/8}\le\sqrt{t/13}-a\le 2ct^{3/8}$.
   There are $\gg_c t^{3/8}$ such $a$. For each, the interval
   of positive $b$ satisfying $t\le13(a^2+b^2)\le t+t^\gamma$
   has length $\gg c^{-1/2}$ since its endpoints are
   $\asymp\sqrt c\,t^{7/16}$ and their squared difference is
   $t^{7/16}/13$. Take $c$ sufficiently small for a multiple of
   2730 to fit. The same multiplicity bound applies, and the
   interval in $k$ has at most one square for large $t$.

At sparse scales $X_i=2^{2^i}$ starting sufficiently late, partition
the first interval into pieces of length at most $X_i^{1/4+2\eta}$.
By averaging with $\epsilon<\eta$ one piece contains at least
$2M_i$ eligible integers, $M_i=\lfloor X_i^\beta\rfloor$.
Choose $2M_i$ in order. Assign a common sign $\sigma_i$ to the first
$M_i$ and its opposite to the rest, in units of eight. Pair each
first-half integer with one second-half integer to obtain $M_i$
**pulses**, each the difference of two signed atoms. Their
cumulative sum has a peak of absolute size $M_i$ at the last
first-half integer. Reserve all these eligible integers in advance.

Choose a shared return $y_i$ within $O(X_i^{1/4})$ of this peak,
using bounded gaps. The sum there is still
$\sigma_i(M_i-O(X_i^{1/4}))$ since each integer is used at most
once. Choose $\sigma_i$ to agree with the sign of $LN(y_i)$,
using either sign at zero.

## Preserving every local dilation while localizing its effect

Let $[s]$ be the operator sending an atom at $m$ to an atom at
$sm$. These operators multiply by $[s][t]=[st]$. Use
$$
 \begin{split}
 \mathcal S&=\{2^a5^b9^c49^d:a,b,c,d\ge0\},\\
 U&=\sum_{s\in\mathcal S} w(s)[s],\qquad
 w(2^a5^b9^c49^d)=b+1,\\
 V&=(I-[2])(I-[5])^2(I-[9])(I-[49]).
 \end{split}
$$
Then $UV=VU=I$ by geometric series, understood locally on
positive integer indices. All coefficients of $V$ are supported up
to $C=2\cdot25\cdot9\cdot49$. Put $U_D=\sum_{s\le D}w(s)[s]$
over $\mathcal S$ and
$$
                        R_D=VU_D-I .
$$
This is supported on $D<s\le CD$. Its absolute coefficient sum
is $O(\log^5(2D))$ by counting the four exponents and bounding
$w(s)$. The distinction between $U_D$ and $U$ matters.
Simply discarding all large copies would break local identities.
Keeping all copies of an isolated pulse without further corrections
would dilate its width by an arbitrarily large factor.

For each pulse $\xi$ with endpoints in $[Y,Y+Y^\gamma]$, where
$Y$ is the smaller endpoint, put $D=Y^{1/32}$. This applies to
all initial pulses when the starting scale is large. The source
$\xi+R_D\xi$ would have exactly the desired localized output
$U_D\xi$ under $U$. But the atoms of $R_D\xi$ are at ineligible
locations. Treat each signed unit atom of $R_D\xi$ before
cancellation separately. Replace its location $t=sm$ by an unused,
unreserved eligible integer in $[t,t+t^\gamma]$. Let
$\widetilde R_D\xi$ denote the sum of these rounded atoms. For
each such replacement generate a child pulse at the new location
minus the old one with the corresponding sign. Its smaller
endpoint is $t>Y^{33/32}$ and its length is at most $t^\gamma$.
Repeat the procedure on each child, which need not have eligible
endpoints itself.

Here are the details justifying the infinite recursion. The list
of requested locations can be ordered by increasing $t$, breaking
ties arbitrarily, since all later generations move strictly
upward. Count even requests before their new location has been
chosen. Let $Q(T)$ count initial pulses and requested child pulses
of smaller endpoint at most $T$. Every parent of a noninitial pulse
counted here has smaller endpoint at most $T^{32/33}$ and generates
$O(\log^5(2T))$ requests. Thus
$$
 Q(T)\le C_1 T^\beta+
        C_2\log^5(2T)\,Q(T^{32/33}).
$$
By induction $Q(T)\ll T^\beta$, since the second term evaluated
at the proposed bound is $o(T^\beta)$. The bound holds uniformly
on any partial construction. For a request at $t$, at most
$O(t^\beta)$ reserved or previously chosen slots in that interval
can be unavailable, while the second abundance supplies more.
Taking the starting scale sufficiently large makes every choice
possible.

Let $\mathcal F$ be the sum of the **initial** pulses plus the
rounded atoms $\widetilde R_D\xi$ from every pulse, initial or
descendant. Its support consists only of distinct eligible
positions with signed unit coefficients. Then
$$
       U\mathcal F=\sum_{\text{all pulses }\xi} U_{D(\xi)}\xi .
$$
Indeed the right side before applying $U$ is the sum of all
$\xi+R_D\xi$. The noninitial $\xi$ are exactly the residuals
$\widetilde R_D\xi-R_D\xi$ over all parents. This cancels every
unrounded term. All sums are finite at each cutoff.

Now set $\widetilde r=r_2+8U\mathcal F$. Every changed coefficient
has a unique decomposition $n=sm$ with $m$ eligible and
$s\in\mathcal S$. The change is $\pm 8w(s)$ and the original value
is $w(s)r_2(m)$. This proves all asserted positivity, size, support,
congruence and local-scaling properties. Only the identity using
$U_D$ is used to estimate the discrepancy.

## Cost and the surviving peaks

The cumulative sum $B$ is a signed sum of interval indicators.
Consider the indicators from $U_D\xi$ on $[0,T]$. Their total
absolute coefficient mass is $O(T^\beta\log^5(2T))$ by $Q(T)$.
Each has length bounded by $D Y^\gamma\le T^{15/32}$.
Consequently the first absolute integral is
$O(T^{\beta+15/32}\log^5(2T))=o(T^{3/4})$.

On $J<j\le 2J$ put $X=x_J\asymp J^{4/3}$. At a fixed dilation,
each indicator meets at most $O(X^{15/32-1/4})$ grid points by
the lower spacing bound. For shell comparisons on
$\mathcal I_X$ it affects at most $O(X^{15/32-1/4}\log X)$
centers across all widths by the same spacing estimate applied
to each of the three arguments. The triangle inequality in
unnormalized $\ell^q$ and division of the **values** by $X^{1/4}$
bound the sum of $q$th powers in either test by
$$
             \ll_q X^{q\eta+7/32}\log^{5q+1}(2X)=o(X^{1/2}),
               \qquad 2\le q\le p .
$$
For the grid, division by the number of samples, of order $X^{3/4}$
even on the shared returns, proves the stated averaged estimate.

At $y_i,80y_i,2000y_i,160000y_i$ the pulses of the current initial
group contribute only through the respective multipliers
$1,80,2000,160000$ for all sufficiently large $i$. All four lie
below the cutoff and no different integer multiplier can reach
the same interval since the original relative width tends to zero.
The respective weights are $1,2,4,5$. Future initial groups are
absent. Earlier initial groups have $O(X_i^{\beta/2})$ pulses, and
the total number of **all** noninitial pulses through $400000 X_i$
is $O(X_i^{32\beta/33}\log^5(2X_i))$ by the same parent count.
Even with all localized copies these contributions are $o(M_i)$.
Therefore
$$
 (LB)(y_i)=8\sigma_i M_i
       \left(1-\frac2{80}-\frac4{2000}+\frac5{160000}\right)
           +o(M_i).
$$
The coefficient in parentheses exceeds $.97$. The chosen sign
proves the claimed large filtered values on the actual shared
returns.

This example separates control of the Euler factors at the four
marked primes from control of the remaining multiplicities. The
latter were freely edited at a sparse set of shells. A proof for
the true disk must use information that excludes those edits.

## The same obstruction survives recursive sampling

The edits can also be hidden from the
[high moments with a common deletion](torus-hardy-moments.md) and
the [Gaussian limit with every depth accepted](torus-hardy-shared-chain.md).
Here are the quantitative reasons.

At scale $X$, the indicator count and grid spacing already used
give support size $O(X^{\beta+7/32}\log^5(2X))$ for the change
in the four-count filter on the ordinary grid. For roots on a
dyadic block and $400^s\le R^\sigma$, $R=\sqrt X$,
$\sigma<1/5$, even counting **all** indices at the descendant
scale gives at most
$$
      X^{(1+\sigma)(\beta+7/32)+o(1)}=o(X^{3/4})
$$
affected roots, with a power saving uniform in $s$.
Here $(1+1/5)(1/4+1/64+7/32)<3/4$.
One may enlarge the common deletion by this union at all depths.
The lost model moments on these extra roots are negligible by
Cauchy–Schwarz with twice the order on the truncated sums.
The same support estimate over a prefix follows by dyadic
summation, and the [all-depth selection](torus-hardy-shared-chain.md#finding-the-roots-without-multiplying-densities)
costs only $J^{o(1)}$ in density. In particular weak convergence
is unchanged. The earlier $q$-power estimate summed over the
prefix, followed by the triangle inequality and the same subpower
loss, also preserves the untrimmed fixed moments in that theorem
if $p$ in this construction is chosen at least 12.

Even the [large-value estimate (1)](torus-hardy-peaks.md)
for the filtered disk on the root grid survives. The perturbation
in normalized units has height $\ll X^{\eta+o(1)}$ and the
above support exponent satisfies
$\beta+7/32<3/4-(2+871936/94971)\eta$ for $\eta<1/64$.
Below twice this height the second term of the estimate absorbs
the support, and above it the original estimate at half the
threshold suffices. None of this supplies the exact Fourier
formula for the modified shells. In particular their retained
local identities do not justify applying the truncated circle
formula to them.
