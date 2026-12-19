# At fixed width the first rise in excess is irreversible

**PROVED.** Keep the [four original binary observations](../../../research/rule30-west-doubling.md). Sample every prefix length $N\ge N_0=98d+322$ at a fixed width $d\ge1$. Use any connected differences of the available starts, so one can move by a single date. For the actual singleton the maximum excess $e(N,d)$ has at most three successive regimes.

1. It stays constant.
2. It increases by **one at every date**.
3. It equals $d$ forever.

Empty regimes are allowed and the first may last forever. In particular a rise followed by a new flat step below $d$ is impossible. At every unsaturated step at most **one** choice of the next center bit can keep the excess flat. We give a finite test deciding whether *any* continuation of the observed bits can keep the four tables deficient forever. If it can, that continuation is unique. Testing whether the physical center follows it forever remains **OPEN**.

These statements hold for every formal binary word beginning with 11, using $G_i=(1+z)C+D_i B$ with $B_t=c_tc_{t+1}$, and $D_i$ as in [the joint calculation](RULE30-NIM-JOINT-BASIS.md). For the singleton the initial west vanishes and these really are the exterior observations. A formal continuation need not be realizable by Rule 30.

## Freeze the kernel once

The rows at successive lengths span nested spaces. For example use all first differences between successive starts. If all four tables are deficient at $N_0$, recover the common rational pair $C_*=U/S,B_*=V/S$ and the four base costs $b_i$ of [the finite charge formula](RULE30-NIM-JOINT-BASIS.md#the-exact-finite-charge-for-a-missed-prediction). Keep this **one pair** forever, even after a table fills. Put
$$
 X_i=(1+z)C_*+D_i B_*,\qquad T_i=\operatorname{ord}_z(G_i+X_i),\qquad b=\max_i b_i .
$$
An exact identity has order $+\infty$. For every $N\ge N_0$,
$$
 r_i(N,d)-d=\min\{d,b_i+(N-T_i)_+\},\qquad
 e(N,d)=\min\{d,\max(b,N-\min_i(T_i-b_i))\}.                \tag{1}
$$
Indeed every later kernel is contained in the first one, so all its triples still vanish identically at the original $X_i$. The multiplier count at the longer length imposes precisely another divisibility by $z^{(N-T_i)_+}$ in addition to the fixed degree and $1+z$ conditions for the primitive relation. The positive part of the remaining dimension handles saturation. If some table was full at $N_0$, the maximum is already $d$ forever.

For next-bit uniqueness, if a maximizing observer already has positive delay cost it must rise. Otherwise keeping it flat requires $G_{i,N}=X_{i,N}$. The coefficient of $c_N$ is one and everything else is known since $D_i$ starts at degree two. Different maximizing observers might request opposite bits. Individual zero discrepancies do not guarantee a common extension.

## Finite test for a permanent plateau

One can start at **any** eligible length $N$ where $e<d$. Put $m=N-d-3$ and solve the ordinary joint recurrence problem through lengths $m,m-1$. It recovers the required pair uniquely. Indeed the pair above has
$$
 H=\max(\deg S,1+\deg U,1+\deg V)\le H_d=\lfloor(4d+16)/7\rfloor
$$
by the [shared cancellation bound](RULE30-NIM-JOINT-BASIS.md), using $e\le d-1$. Any two pairs of order at most $H_d$ agreeing this far coincide by cross multiplication, since $m-1>2H_d$. In particular $J(m)=H$ after common reduction. The [packed algorithm](rule30_joint_basis.cpp) retains the polynomials of its basis in memory, with a minimum-order row whose denominator has constant one.

A continuation avoiding saturation exists in the formal stream model **if and only if** both tests pass.

* The predicted $C_*$ agrees with the full $N$-bit input.
* With $L=H(H+1)/2$, the first $L$ coefficients of $B_*$ equal $c^*_t c^*_{t+1}$ for the predicted center bits.

To see why the second test is finite, let $P$ be the common monic forward recurrence of order $H$. The $H$-bit shift state for $C_*$ evolves linearly. Its pair products including squares form a linear system of dimension $L$. The squares evolve by the original shift matrix over the binary field. Therefore the characteristic polynomial of this system is divisible by $P$, by block triangularity. Both the product stream and $B_*$ satisfy that characteristic recurrence, even if $P$ has a zero root. Agreement through $L$ makes the streams identical.

If both tests pass, continuing by $C_*$ works by (1). Conversely if no table ever fills, every $G_i=X_i$ by (1). Subtract any two to force $B=B_*$ and then $C=C_*$. Thus the two tests are necessary. In particular when the first test fails, a single discrepancy has already ruled out an infinite plateau even if the largest table is still flat today.

**Deadline.** Failure of either test forces a full table by length
$$
                  \max(N,L+1)+d+3 .
$$
Indeed by $K=\max(N,L+1)$ either the center differs in its first $K$ bits or the products differ in their first $K-1$. The series $D_0+D_1$ has order three. If both corresponding discrepancies vanished through degree $K+2$, subtraction would force the product discrepancy to vanish through degree $K-1$, then the center through degree $K-1$. Thus $\min T_i\le K+2$. In (1) the base costs are nonnegative, giving the claim. Indeed the primitive constant coefficient is a nonzero polynomial. Its vanishing would give a rational root $P/V$ of the irreducible transport equation.

## A center-only formula after a quadratic sample

If $B_*$ passes the product test, let $T$ be the first missed center bit. The product cannot disagree before $T-1$, and all $D_i$ start at order two. Thus **every** $T_i=T$, including the case $T=\infty$. The rise then starts immediately after the first bad prediction in all four tables with no relative delay.

For a rational binary word $Y$ beginning 11 let $b(Y)$ be the maximum of the four base costs for its exact pair with its own adjacent products. Write $\ell_N(C,Y)$ for the length of agreement capped at $N$. For
$$
             N\ge\max\{98d+322,\ d+4+H_d(H_d+1)/2\}
$$
the original, unmodified binary tables satisfy
$$
 \boxed{e(N,d)=\min\left(d,\min_Y\{b(Y)+N-\ell_N(C,Y)\}\right).}     \tag{2}
$$
For every trial $Y$ use its exact primitive relations multiplied by $z^{N-\ell_N}$ and the allowed shifts. This proves the upper bound as in (1) even if the sample is full. In the deficient case $m-1\ge L$, so the recovered pair automatically passes the second test. It attains equality. This formula and the [symbolic formula](RULE30-NIM-SYMBOLIC.md) retain different data. Here the charge includes the actual primitive gcds and we need more dates to ensure product compatibility.

## How few words can remain below a fixed bound?

**PROVED.** For $0\le E<d$ and any $N\ge98d+322$, the number of length-$N$ words starting with 11 and having $e\le E$ is at most
$$
           (1-2^{-1/4})^{-1}\,2^{8(E+5)/7}.
$$
In particular this bound is independent of $N$. For order $H$ there are at most $2^{2H}$ choices of $S,U$. The full numerator $V$ is forced by the first $H$ products of the predicted center, since $m-1\ge H$. Choose a deterministic observer with maximum $b_i$. Its base cost is at least $7H/4-5$ by the same two place bounds. Hence $H\le4(E+5)/7$. The prefix of its observation agrees with $X_i$ except for at most a terminal segment of length $\lfloor E+5-7H/4\rfloor$. This much observation uniquely reconstructs the center to the same length, one bit at a time. Count the possible suffixes freely. Summing $2^{E+5+H/4}$ gives the bound. It supplies no probability law for the deterministic singleton.

**FINITE-EXACT.** Run `python3 -B rule30_nim_plateau.py` here. The [checker](rule30_nim_plateau.py) uses every period word of lengths one through five after the head 11, width 24 and a prescribed first error either two dates before or three dates after $N_0$. It applies further edits, checks the recurrence compatibility test, and computes 13,144 individual binary ranks directly by elimination through one date beyond $T+d$. The four predicted growth curves all agree. A negative compatibility control uses $C_*=1/(1+z)$ and $B_*=C_*+z^4$.

The remaining physical question can now be stated as a prediction problem. For arbitrarily large widths one must force either deficiency to fail, or the single compatible continuation to miss at least once. [Temporal filters beside the center](RULE30-NIM-FLANKS.md) give a necessary condition for that continuation to be physical. Neither finiteness of the dictionary nor the forced future growth after one error proves such an error will occur.
