# A small source needs a long odd stretch or a long wait at the wall

**PROVED using the [surviving arc theorem](GILBREATH-SURVIVING-ARC.md), [primitive cuts](GILBREATH-ROUTE-GCD.md) and the [delayed second payment](GILBREATH-FOUR-DATES.md#what-a-delayed-second-payment-costs-in-height).** All heights here are half-gap units. Let $p_i$ be consecutive odd primes starting with 3, $g_i=(p_{i+1}-p_i)/2$, $W_t=(D^t g)_0$, where $D$ takes absolute adjacent differences.

Consider **every** pair of dates
$$
              W_s=1,\qquad W_{s+1}=\cdots=W_{n-1}=0,\qquad W_n=h>1 .
$$
This includes a first failure, and allows earlier failures before $s$. Trace the larger parent from $W_n$ back to its source half-gap $G$. Write $H_j$ for the height on this path at time $j$ and $m_j=H_{j-1}-H_j$ for the payment, exactly the skipped parent's height. Put $u=n-s$ and let $L$ be the longest interval of consecutive **odd** heights through row $s$, allowing changes between odd heights. Fix $0<\alpha<1$.

For all sufficiently large $n$, if $L\le n^\alpha$, then

* **$G\ge14$**, so the source prime gap is at least 28.
* If $u\le n^\alpha$ as well, **$G\ge15$**, so the source gap is at least 30.
* At $G=14$ the arrival is $h=2$ or $3$. The positive payment amounts, omitting zero dates, must begin with $(1,2,1)$ or $(1,1,1,1)$ and continue with exactly $10-h$ unit payments. The second positive payment occurs at date 2. The last payment in that opening tends to infinity in date. For any such sequence with $L\le n^\alpha$, both $s$ and $u$ are $n^{1-o(1)}$.

In particular for sources at most thirteen the actual winner must spend $n^{1-o(1)}$ consecutive rows at odd heights. For bounded sources this also forces a **single unchanged odd height** to last $n^{1-o(1)}$ rows, since each positive payment lowers the height by at least one. All statements are asymptotic necessities. No numerical onset is claimed.

## Four late intervals must fit

The [last-one identity](GILBREATH-FIRST-FAILURE.md) puts the winner at $(s,u)$ with height $X=h+1$. It pays one at $s+1$ and nothing later. Only the displayed wall segment is needed for this identity, so the interpolation and pairing in the arc argument apply without any earlier safety hypothesis. Also $s=n^{1-o(1)}$ by the [prefix period exclusion](GILBREATH-CUT-PACKING.md#where-the-prime-input-is-used).

Choose $\max(\alpha,2/3)<\lambda<\lambda'<1$. Select a time $T$ between $\lceil n^\lambda\rceil$ and $2\lceil n^\lambda\rceil$ at which $Y=H_T$ is even. There is such a time by the length assumption. By the [four assigned dates](GILBREATH-SURVIVING-ARC.md#one-slope-must-survive), there are at least four exits above $n^{\lambda'}$, counting a single possible extra mask at $s+1$ for odd $h$. Every ordinary exit has its paired entry after $T$ because the stretch lasts at most $n^\alpha$. Thus, on this same path,
$$
                 Y\ge h+8 \quad(h\text{ even}),\qquad
                 Y\ge h+7 \quad(h\text{ odd}).                     \tag{1}
$$
In particular $Y\ge10$. For even $h$ the last unit belongs to an ordinary exit. For odd $h$ it is the extra payment.

## Move the test back to an even ancestor

If $u\le n^\alpha$, take the last even height through $s$, at date $t$. For odd $h$ this is $s$ itself. For even $h$ go back through the final odd stretch. Hence $s-t\le n^\alpha$, $t=n^{1-o(1)}$, $H_t\ge4$. The left endpoint $x$ of the ancestor's support is at most $u+s-t\le 2n^\alpha$, since each backwards step moves it by at most one.

On the full label interval $[x,x+t+1]$ use [height interpolation (3a)](GILBREATH-SIGN-PRICE.md#exactly-which-changes-of-direction-are-visible) on this shorter path. All odd stretches have a real exit by $t$, since $H_t$ is even. There is **no end correction**. If there were at most three exits above $n^{\lambda'}$, take $D$ the least dyadic strictly above $n^{\lambda'}$. All earlier terms give a $D$-periodic word. The [common-origin expansion](GILBREATH-EIGHT-NIM.md#the-high-bits-cost-at-most-three-times-the-exit-weight) gives at most three unrestricted masks plus boundedly many run tests for the remaining terms. On an internal power band above $D$ one can absorb those run tests into the low table or freeze them, exactly as in the [two-mask proof](GILBREATH-TWO-MASKS.md#from-masks-back-to-payments). Such a band fits inside the ancestor's interval because of the bounds on $x,t$. This contradicts the three-mask exclusion in the unattained case and the [rank bands](GILBREATH-RANK-BANDS.md) in the attained case. Four genuine pairs after $T$ now give
$$
                            Y\ge H_t+8\ge12.                      \tag{2}
$$
No new arithmetic estimate on the length of a wall zero run was used. Its role is to put the **same earlier ancestor** over a prime-rank band.

## The first two payments cannot be the whole opening

Assume $G\le21$, since larger sources already satisfy the claimed lower bounds. There is a payment at date one. By [primitive cuts](GILBREATH-ROUTE-GCD.md), the supporting block of the ancestor at $T$ has gcd one on each fixed early row for all sufficiently large $n$. Thus there is at least one more positive payment through $T$. If there were exactly two, the second date $k$ would tend to infinity, and $\gcd(Y,m_k)=1$ by the route identity at row one. Therefore $m_k$ is odd. The height $H=Y+m_k$ just after date one is odd and at least 11.

Before date $k$ the $k$ raw half-gaps in the support are all congruent to $m_1$ modulo $H$. By the delayed-payment argument every prime divisor of $H$ divides $m_1$ for large $n$, since $H$ is bounded and odd. But for $H=11,13,15,17,19$ we have $H+\operatorname{rad}(H)\ge22$, where the radical is the product of its distinct prime divisors. This contradicts $G\le21$. Hence at least three positive payments occur through $T$.

By (1), $G\ge13$. Equality would force $Y=10$ and three unit payments through $T$. The first comparison would involve the adjacent half-gaps 13 and 1. Both are 1 modulo 3, so the three odd primes would advance twice by 2 modulo 3, visiting zero. They cannot start at 3, whose first two half-gaps are 1 and 1. This rules out 13. Under (2) the three earlier payments already give 15.

## What survives at fourteen

At $G=14$ necessarily $Y=10$ by evenness. Equality in (1) forces the claimed arrival heights and all later payments to be units. The opening costs four in at least three positive payments. A first payment of two would put 14 next to 2, both 2 modulo 3, again impossible. The second payment is immediate. A zero charge at date 2 requires an adjacent equal pair of raw gaps, since the skipped parent is a first difference. Either 1 or 14 must repeat. Each repeats a nonzero increment modulo 3, which would hit zero among the three primes. The exception starting at 3 has gaps $1,1$ but cannot neighbor 14 since the next gap is 2. Thus date 2 is paid. With only three opening payments we have $\gcd(Y,m_{\rm third})=1$ by the primitive row-two cut, forcing that payment to be one. Finally primitivity beyond every fixed date forces the last opening payment to escape to infinity.

The local starts are real. The primes $(2963,2969,2971,2999)$ give half-gaps $(3,1,14)$ and payments $(1,2)$ from fourteen. The primes $(10399,10427,10429,10433)$ give $(14,1,2)$ and payments $(1,1)$. These starts alone do not certify the required later history.

**OPEN.** A long odd stretch can encode many changes of direction between zero payments. The theorem imposes no cap on its length in the actual prime array. At fourteen, the second conclusion excludes every fixed power saving in $u$ by increasing $\alpha$ if necessary. It does not bound $u$ itself.

**FINITE-EXACT controls.** Run `python3 -B gilbreath_openings.py` in this directory. The [checker](gilbreath_openings.py) enumerates compositions of $G-Y$ for $G\le21$ and even $Y$ at least 10 or 12 under the displayed necessary tests. It checks both prime blocks by trial division. It also verifies the [moving window calculation](GILBREATH-THREE-WINDOWS.md) through date 64 over all starts, displacements and one full period, totaling 2,875,574 reads.
