# Extending reflected runs into adjacent empty pairs

**PROVED with the inputs indicated below.** Keep the actual disk
coefficients throughout the moment estimate. With radius $R$, dyadic
band $M\le R$, $Q=R/M$ and the smooth $S_M$ of
[the band proof](../05-knowledge/results/cassidy_same_shells_20261229/BANDS.md),
for fixed real $p\ge8$,
$$
 \boxed{\quad
 \frac{\sqrt M}R\int_R^{2R}|S_M(t)|^p\,dt
 \ll_{p,\epsilon} R^\epsilon
  \left(Q^{(p-6.3348)/2}+M^{-1/2}Q^{p/2-2}\right).\quad}              \tag{1}
$$
For the [smooth fourteen counts](torus-hardy-autocorrelation.md)
at $R=M^{41/40}$ the resulting signed exponent at 160 is
$384163/200000=1.920815$ plus epsilon. The
[prior 6.3 calculation](../05-knowledge/results/cassidy_six_20261229/FULLTURN.md)
gave $1.92125$. The target is $41\beta/40=0.00627476\ldots$,
$\beta=2(1-\rho)$. The middle bound remains **OPEN**.

## Changes to the site proof

Use the [regularized site calculation](../05-knowledge/results/cassidy_six_20261229/SITES.md)
and the [bottom and central interval rule](../05-knowledge/results/cassidy_six_20261229/FULLTURN.md)
at commit 6f45613c38. We prove the following estimate for arbitrary
coefficients of modulus at most $M^{-3/4}$ in the band. The number
of $c/\sqrt M$-separated points in any interval of length $T$ at
which the sum has magnitude at least $V\ge1$ is
$$
             \ll_{c,\epsilon}M^\epsilon
               (\sqrt M V^{-2}+T V^{-6.3348}).                      \tag{2}
$$
Constants can absorb fixed subpower coefficient losses as in that
proof. We change the exponent pair for the reciprocal phase and
charge fewer bins when a mirror pair has neither side heavy.

Write $D=V^4$, $\sqrt M=D^a$, $S_0=1.0837$, $B=3.5025$,
$a_0=1.64$. Work first at $V\ge M^\eta$, $a\ge a_0$, for
sufficiently small fixed $\eta>0$. On an interval of length
$D^{a+S_0}$ the desired local count is $O(M^\epsilon D^{a-1/2})$.
For integers $9980\le i<10837$ let
$$
 \gamma_-=i/10000,\quad \gamma_+=(i+1)/10000,\qquad
 \alpha=\max(0.031,\gamma_+-1+0.00001).
$$
Take a common regular refinement over these fixed 857 rows before
any differencing. The loss is a fixed power of $\log D$ for each
fixed $\eta$. Use the rows at reciprocal lengths
$D^{\gamma_-}\ll L\ll D^{\gamma_+}$. Shorter lengths cost
$O(D^{0.499})$ per pair as in the original Gram expansion.
For the remaining lengths it suffices to save
$D^{-\alpha/2}\sqrt{\log D}$ in the normalized average $U_L$
of that expansion, since $\sqrt L D^{-\alpha/2}\ll D^{0.499995}$.

For the phase $A/\ell$ on $[L,2L]$, $F=|A|/L$, the normalized
sum over any subinterval costs
$$
  \ll\begin{cases}
  1 & F\le1,\\
  F^{-1} & 1\le F\le L^{1/2},\\
  D^{-2\alpha} & L^{1/2}\le F\ll D^{B-\gamma_-}.
  \end{cases}                                                       \tag{3}
$$
Use [monotone phase increments](torus-hardy-sites.md#setup-and-reciprocal-estimates)
in the second range and the second derivative estimate through
$L^{3/2}$ in the last range. Above $L^{3/2}$ apply
[Bourgain, Theorem 6, pp. 20–21](https://arxiv.org/pdf/1408.5794#page=20).
In the theorem's notation the length parameter is $2L$, the phase
parameter is $F/2\ge2L$ for large $L$, and the derivative after
conjugation if needed is exactly $|A|/\ell^2$. It is a monomial
on the whole interval. The theorem allows subintervals and gives
after division by $L$ the bound
$$
        L^{-1/2} F^{13/84+\epsilon}
       \ll D^{-(55\gamma_- -13B)/84+O(\epsilon)} .
$$
The smallest excess of $(55\gamma_- -13B)/84$ over $2\alpha$
is $37/1400000>0$. Also $\gamma_-/4>2\alpha$. Take the loss
sufficiently small. Partial summation permits the bounded variation
weights.

Use bottom region $[-a,B-a-S_0]$ in length exponents and $2r$
equal bins on $[B-a-S_0,a+S_0]$, with
$r=\lceil(2a+2S_0-B)/1.5\rceil$ and width $h$.
Include the extra cuts at $B/2\pm\alpha$ for every row.
Then $0.486225\le h\le0.75$ by checking $r=2$ at $a=a_0$,
and $h>1/2$ for $r\ge3$. In particular $h>5\alpha$.
We also have
$$
    B-3h-S_0-2\alpha\ge0.00138,\qquad
    B/2-S_0-2\alpha-1/2\ge0.00013 .
$$
These comparisons are enough for the grouping rule in FULLTURN.
Indeed on the bottom, for a chosen first interval of mass at
least $\alpha$ including the bottom, the probability of
$F\le Z$ where the weights contribute is $O_c(ZD^{-\alpha})$
for $Z\ge1$ by spacing. Average (3) dyadically there.
On the other bins a second difference chosen in an interval of
mass at least $2\alpha$ with summed length exponents in
$[B-3h,B]$ has $D^{B-3h-S_0}\ll F\ll D^{B-\gamma_-}$ except
with probability $O(D^{-2\alpha})$. Apply (3) again. The two
Cauchy–Schwarz steps give the stipulated bound for $U_L$ if
any such contiguous first interval has mass at least $\alpha$.

## Why five units per empty pair suffice

Suppose the grouping rule fails. Number bins from 0 to $2r-1$.
Pair lower bin $i$ with upper bin $2r-2-i$, $0\le i\le r-2$.
A heavy bin has mass at least $2\alpha$. Record $L$ or $U$
for a heavy lower or upper member and $E$ if neither is heavy.
The partner sums $2r-2$ and $2r-3$ exclude two heavy members
in a pair and exclude adjacent $LU$. For each constant run of
$L$ or $U$, the opposite bins have mass below $\alpha$ in total
because they form a contiguous eligible first interval.

We retain the endpoint accounting of
[FULLTURN](../05-knowledge/results/cassidy_six_20261229/FULLTURN.md#saving-the-two-endpoint-charges).
The first run includes the bottom for initial $U$. Otherwise
charge one extra $\alpha$. For terminal $L$ the central bin
$r-1$ is already covered by adjoining it to the last opposite
run. For terminal $E$ it costs $2\alpha$, and for terminal $U$
it costs $\alpha$ after deducting the deficit from width $h$
of the heavy bin $r$. This last step uses the two cuts at
$B/2\pm\alpha$, with sums in $[B-2h,B]$.

There are also two interior extensions.

* In $LE$ the upper member of the empty pair can join the
  opposite run of the preceding $L$. Its index plus the heavy
  lower index equals $2r-3$.
* In $EU$ the lower member of the empty pair joins the opposite
  run of the following $U$ by the same index sum.

Both extensions preserve contiguity. In $LEU$ they use different
members of $E$. An $L$ run followed by $E$ cannot be terminal,
and a $U$ run preceded by $E$ cannot be initial. A terminal
$U$ run preceded by $E$ extends toward the central bin at
its other end. If the first pair is $E$ we still allow the
separate bottom charge.

Write $e$ for the number of $E$ and $A$ for the number of $LE$
and $EU$ transitions together. The number of nonempty constant
runs is exactly $[\mathrm{first}=U]+[\mathrm{last}=L]+A$.
Count starts of $U$ and ends of $L$, using the forbidden $LU$.
In units of $\alpha$ the runs, endpoints and empty members cost
at most
$$
  [\mathrm{first}=U]+[\mathrm{last}=L]+A
   +[\mathrm{first}\ne U]+2[\mathrm{last}=E]+[\mathrm{last}=U]
                    +4e-2A
       = 2+4e+[\mathrm{last}=E]-A\le 2+5e .
$$
With the top bin and all heavy members included, total mass
is at most
$$
     h+(r-1-e)h+(2+5e)\alpha+o(1)
       \le rh+2\alpha+o(1)
       = a+S_0-B/2+2\alpha+o(1)<a-1/2-o(1).
$$
This contradicts the total mass after regularization of more than
$D^{a-1/2}$ starting sites. The upper bound on $U_L$ now absorbs
the far pairs in the Gram inequality, as in the cited proof.
For $a<a_0$ use the [fixed derivative calculation at $k=5$](../05-knowledge/results/cassidy_six_20261229/ERROR.md#counting-the-high-values-before-integrating)
since $a_0/28+S_0(57/140)<1/2$. For $1\le V<M^\eta$ absorb
$V^{0.3348}$ by the choice of $\eta$ in the original sixth
moment count. Counting the local intervals gives (2) because
$2+4S_0=6.3348$.

## The deterministic moment and the signed combination

Use the [physical disk maximum and height summation](../05-knowledge/results/cassidy_six_20261229/BUDGET.md).
For $V\ge1$ each dyadic height costs at most $R^\epsilon$ times
$V^{p-6.3348}+(\sqrt M/R)V^{p-2}$ after normalization.
The disk gives $V\ll_\epsilon R^\epsilon\sqrt Q$ and the ordinary
second moment controls smaller heights. This proves (1).
The [smooth kernel argument](torus-hardy-edges.md#passing-to-the-actual-gap-counts)
is unchanged. In particular at $p=160$ any subcollection of
$$
                      R^{1-\beta/76.84}\le M\le R
$$
costs $O(R^\beta)$ in the original signed autocorrelation
comparison, since $76.8326<76.84$ and the second term in (1)
has strict slack there. Thus $b=1-\beta/76.84$ works in the
[squarefree-product criterion](torus-hardy-coprime.md) as well.
The direct individual estimates concern the smooth kernel.

For $2\le p\le6.44$, combining (2) with the $k=5$ site estimate
as in [FULLTURN](../05-knowledge/results/cassidy_six_20261229/FULLTURN.md#integration)
gives the untrimmed estimate
$$
 \sum_{M\le R}\sqrt M\int_R^{2R}|S_M(t)|^p\,dt
       \ll_{p,\epsilon}R^{1+(6250/94791)(p-6.3348)_++\epsilon}.
$$
Indeed the second term in the $k=5$ count, divided by $R$,
costs $M^{5/114}V^{-2-280/57}$ up to subpowers.
Use $M\ll_\epsilon R^{1+\epsilon}/V^2$ to bound this by
$R^{5/114+\epsilon}V^{-7}$. The competing powers $V^{-6.3348}$
and $R^{5/114}V^{-7}$ cross at $V=R^{6250/94791}$.
The residual term after integration is bounded by
$R^{-1/2} V^{p-3}$ times a subpower, since $M\ll_\epsilon R^{1+\epsilon}/V^2$.
It is harmless by $(6.44-3)27/208<1/2$ with the
[pointwise input used in that argument](torus-hardy-sites.md#untrimmed-moments-across-all-bands).
The exact budget $R^{1+\beta}$ therefore holds throughout
$2\le p<6.3348+(94791/6250)\beta=6.42764544\ldots$.

The [finite checks](../04-computation/experiments/torus_hardy_positive.txt)
cover all 857 parameter rows, the endpoint accounting on short
words and the crossover arithmetic. The estimates above use
the analytic proof for unbounded scales.
