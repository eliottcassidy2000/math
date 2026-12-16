# A spatial covariance test for the Rule 30 center frequency

**PROVED reduction, open cancellation.** For the single black seed,
if the frequency of center changes stays bounded away from
zero, balance reduces to cancellation of explicit spatial covariances on
three consecutive sites. The estimate below is uniform even when the
change frequency varies. If that frequency approaches zero on a
subsequence, every limiting row law there is a mixture of just three
fixed rows. These alternatives do not settle
[Prize Problem 2](https://www.rule30prize.org/).

The [eastern moment method](rule30-eastern-moments.md) uses a hypothesis
on spatial entropy to obtain normality. Here we only seek the one-site
frequency. The local spin identity also appears in the
[prize archive](https://www.wolframcloud.com/obj/rule-30-prize/Agents/submissions)
under R30-20261102-eb2e05 and R30-20261208-f08497. The additional step
is to quantify how much of a remote spatial bias can survive a succession
of gates when the center is changing.

## The finite bound

Take **any** Rule 30 history \(x_t(i)\), with
\(x_{t+1}(i)=x_t(i-1)\oplus(x_t(i)\lor x_t(i+1))\).
Average over \(0\le t<N\) and denote this average by \(E\). Set
\[
 S_i=(-1)^{x_t(i)},\quad G_i=(-1)^{x_t(i)\lor x_t(i+1)},\quad
 b_i=E S_i,\quad r_i=\Pr(x_t(i)=x_t(i+1)=0),\quad
 g_i=E G_i=2r_i-1,\quad e_i=\operatorname{Cov}(S_{i-1},G_i).
\]
Let \(\tau=N^{-1}\#\{0\le t<N-1:x_t(0)\ne x_{t+1}(0)\}\).
For any integer \(m\ge1\) use
\[
 P_i=\prod_{i<j\le0}g_j,\qquad
 Q=P_{-3m-1},\qquad A=\sum_{i=-3m}^{0}P_i e_i,\qquad
 H_m=\sum_{k=1}^m 1/k .
\]
Then
\[
 \boxed{\left|b_0-A\right|
   \le |Q|+\frac{2(3m+1)}{N},\qquad
 |Q|\le\exp\left(\frac{2m}{N}-\frac{2\tau H_m}{21}\right).}       \tag{1}
\]
There is also an information bound
\[
 A^2\le(1-Q^2)\sum_{i=-3m}^0\frac{e_i^2}{1-g_i^2}
 \le(1-Q^2)\,2\ln(2)\sum_{i=-3m}^0 I(S_{i-1};G_i),           \tag{2}
\]
with zero terms for constant gates and information in bits.

Indeed the update in spins gives
\[
 b_i=g_i b_{i-1}+e_i+2(x_N(i)-x_0(i))/N .
\]
Iteration proves the first inequality of (1). For (2) apply Cauchy–Schwarz
and telescope \(\sum P_i^2(1-g_i^2)=1-Q^2\). Each normalized covariance
square is the variance of \(E(S_{i-1}\mid G_i)\), since the conditioning
variable has just two values. Binary entropy has second derivative at most
\(-4/\ln 2\). Applying the corresponding concavity bound to the conditional
probabilities of \(S_{i-1}=1\) gives the last inequality, including the
factor four between the two variances.

## Why the product contracts

A site held black for nine ticks forces its next two eastern sites to
be white and black immediately thereafter. This is the first case of
[the kit's black shield](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/lean/Ruliology/CellularAutomata/Rule30BlackRuns.lean#L143-L165).
For a direct proof encode its first five neighbors by \(z\in[0,31]\),
nearest first in the low bit. From every current state permit either
sixth bit \(u\) and take both successors
\[
 ((2z+1)\mathbin{\mathrm{XOR}}
     (z\mathbin{\mathrm{OR}}\lfloor z/2\rfloor
            \mathbin{\mathrm{OR}}16u))\bmod32 .
\]
Starting with all states and coding a set by \(\sum_{z\in S}2^z\),
the masks in hexadecimal are
```
ffffffff f7d7f5d7 e7d7e5d7 e7d7e557 e6d7e457
c6d7c457 c6c7c447 46474447 46464446 44444444
```
The last mask has only states congruent to two modulo four.
Applying the test to successive intervals, then iterating east, shows
that during a black interval at distance \(q\) west of the center the
center is fixed after \(9\lceil q/2\rceil\) ticks and through the end.

Suppose instead that the site is white throughout \([a,b)\). Its next
neighbor is nondecreasing there, since its update is its own OR with
the next bit. Let \(T\) be its first black date in this interval, or
\(b\) if there is none. Until \(T\) this neighbor is white, which forces
the center white at dates \(a\le t<T-(q-1)\) by propagating the zeros
east, losing one tick per step. From \(T\) the black shield fixes the
center after \(9\lceil(q-1)/2\rceil\) ticks. This includes the case
\(q=1\) directly. Hence if a site at any distance \(1\le q\le d\),
\(d\ge3\), is constant during an interval, the number of center changes
with both dates inside it is at most \(6d\). For white the bound
\(q+9\lceil(q-1)/2\rceil\) includes a possible transition between
the two fixed portions.

For \(d=3k\), consider three bonds starting at \(-d,-d+1,-d+2\) and put
\(\epsilon=\sum_{i=-d}^{-d+2}\min(r_i,1-r_i)\).
Delete dates at which any of their indicators of 00 takes its less
frequent value, choosing one convention for ties. At most \(N\epsilon\)
dates are deleted. On each surviving interval one site in this strip
is constant. Indeed if any retained indicator is one, the corresponding
site is white. Otherwise set \(j=-d\). At successive retained dates
\(t,t+1\), sites \(j+1,j+2\) at the second date are the complements of
\(j,j+1\) at the first. Therefore \(j,j+1\) at the first date cannot
both be black. They cannot both be white either, so site \(j+1\)
does not change.

There are at most \(N\epsilon+1\) surviving intervals and at most
\(2N\epsilon\) transitions touching deleted dates. Consequently
\[
            N\tau\le6d(N\epsilon+1)+2N\epsilon
                   \le7d(N\epsilon+1).
\]
Summing over \(k=1,\ldots,m\) and using
\(|g_i|=1-2\min(r_i,1-r_i)\) proves the product bound.

## Consequences for the single seed

Take any subsequential weak limit \(\mu\) of the empirical row laws.
It is time invariant by telescoping. Define the same moments, now in
\(\mu\), and put \(\tau_*=\Pr_\mu(x_0(0)\ne x_1(0))\).

* If \(\tau_*>0\), the infinite western sum
  \(\sum_{i\le0}P_i e_i\), taken in order of increasing distance, equals
  \(b_0\) with truncation error at most \(e^{-2\tau_*H_m/21}\).
  Thus balance in this limit is equivalent to cancellation in that sum.
  A sufficient condition is \(e_i=0\) at every \(i\le0\). More generally
  it suffices that for some \(0\le\lambda<1\),
  \[
             |e_i|\le\lambda(1-|g_i|)|b_{i-1}|\qquad(i\le0).
  \]
  Indeed the factor in the recursion for \(|b_i|\) is then at most
  \(1-(1-\lambda)(1-|g_i|)\), and the same harmonic lower bound makes
  their product vanish. No independence of long spatial blocks is used.
* If \(\tau_*=0\), the center is constant at all future times almost
  surely. On the event it is black, the inverse rule fixes sites to
  the west successively in alternation. On the event it is white,
  site one is nondecreasing and hence constant by stationarity
  conditional on that event. If site one is black we again have
  alternating columns to the west. If site one is white, the rule
  propagates white all the way east and the inverse rule all the
  way west. In the two alternating cases the black shield fixes
  each eastern site after a finite time, so stationarity already
  fixes it at time zero. Thus the only possibilities are mixtures
  of the vacuum and the two spatial checkerboards. Balance here
  requires weight \(1/2\) on the checkerboard black at zero.

Together the tests are necessary and sufficient when imposed on all
empirical limits. In particular, along any sequence on which
\(\tau\log N\to\infty\), taking \(m=\lfloor\sqrt N\rfloor\) in (1)
shows that \(b_0-A\to0\) without passing to a limit.
For the singleton neither the required cancellation nor the
restriction on frozen mixtures has been proved. Frozen rows have
zero covariances and can have maximal bias. Activity alone also
fails as a certificate, as the following finite ring shows.

## Finite controls

Run the [checker](../04-computation/experiments/eight_rule30_balance_transport.py)
with both commands.

```sh
python3 04-computation/experiments/eight_rule30_balance_transport.py
python3 -O 04-computation/experiments/eight_rule30_balance_transport.py
```

It checks the shield independently with cell updates, the exact
covariance expansion including its endpoint terms, the first inequality
of (2) and each three-bond cost on all 4096 twelve-bit ring starts for
24 ticks. The word encoded by 3984 with site zero in bit ten returns
after 24 ticks. It has 15 center changes internal to the sample and
mean spin \(1/3\). On 16,384 singleton ticks the mean-spin numerator
is \(-170\), with 8257 internal changes. The 37-bond product has
magnitude about \(6.48\cdot10^{-12}\). These counts are finite only.
