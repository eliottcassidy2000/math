# Five or six late payments, and a necessary coincidence for three masks

The [stronger counts of seven and eight](GILBREATH-SURVIVING-ARC.md) use this intermediate result.

**PROVED using [the two-mask theorem](GILBREATH-TWO-MASKS.md) and its prime-sign inputs.** Consider an actual Gilbreath first failure at row $n$, of half-gap height $h>1$. Use the larger-parent route and the last earlier wall one at $s$. Suppose that through $s$ each consecutive stretch of odd heights has length at most $n^\alpha$ for some fixed $0<\alpha<1$.

For all sufficiently large such $n$, the following counts refer to **one winner**.

| Final height | Odd payments after $n^\alpha$ | Total positive payments |
|---|---:|---:|
| even | at least 6 | at least 8 |
| odd | at least 5 | at least 7 |

Thus the source is at least 10 in half-gap units. If there are fewer than eight late odd payments in the even case, or fewer than seven in the odd case, three unrestricted masks are necessary. Below we show that they must repeatedly share a required bit **and** have almost opposite phases there.

## Pairing actual entrance and exit dates

Call the end $j=b+1$ of an odd interval $[a,b]$ through $s$ an assigned exit. When $h$ is odd, also assign the last unit at $s+1$ to the extra mask. Indeed $H_s=h+1$ by [the last-one identity](GILBREATH-FIRST-FAILURE.md), so this date is already an interval exit exactly when $h$ is even.

Choose $\alpha<\alpha'<1$. At least three assigned dates must be above $n^{\alpha'}$ eventually. Otherwise take the cutoff $D$ in the [paid mask factorization](GILBREATH-EIGHT-NIM.md#the-high-bits-cost-at-most-three-times-the-exit-weight) to be the least dyadic integer **strictly** above $n^{\alpha'}$. Terms assigned before $D$ are already $D$-periodic. Only two unrestricted masks remain, with a bounded number of residual runs, contradicting the two-mask proof. The attained case uses the same rank contradiction there, since only assigned dates contribute rank.

Each assigned exit $j>n^{\alpha'}$ has a distinct entry at $a\ge j-n^\alpha>n^\alpha$, which is a real odd payment. Entries and exits do not coincide. Only the extra mask in the odd case may lack its own entry. This gives the first numerical column.

Take $\max(\alpha,2/3)<\alpha'<1$ above. All counted dates then exceed $\lfloor n^{2/3}\rfloor$. In addition to the positive first step, there is another positive payment by row $\lfloor n^{2/3}\rfloor$. Indeed the ancestor there has height at least two. Apply [uniform primitivity and the route gcd identity](GILBREATH-ROUTE-GCD.md) to its block with cut at row one. This gives the second numerical column.

## What a triple must remember

Assume the number of odd payments strictly above $n^\alpha$ lies below the stronger thresholds eight and seven respectively. Choose $\alpha<\alpha'<1$ and the cutoff $D$ as above. There are exactly three dates assigned at or after $D$. A fourth would supply enough entries to meet the stronger thresholds. Use the three translated common masks from the paid mask factorization, with shifts $c_1,c_2,c_3$ and orders $M_1,M_2,M_3$. For the optional extra term use the mask itself. The shifts for the other terms are the [common origins of the corresponding intervals](GILBREATH-EIGHT-WINDOWS.md#consecutive-orders-have-a-common-origin).

For every fixed $\alpha'<u<v<1$ and $\epsilon>0$, for all sufficiently large such $n$, there must be a pair $i\ne j$ and a dyadic bit $H\in[n^u,n^v]$ with
$$
 H\mathbin{\&}M_i=H\mathbin{\&}M_j=H,
 \qquad \min_{k\in\mathbb Z}|c_i-c_j-(2k+1)H|<\epsilon H .       \tag{1}
$$
The pair may vary. In particular the **sum of the numbers of binary one-runs in the three absolute differences of origins tends to infinity**. Indeed at $\epsilon=1/4$, the three bits at $H,H/2,H/4$ of the absolute difference must be $100$ or $011$. Each such test marks a transition between bits $H$ and $H/2$. Arbitrarily many disjoint fixed exponent bands force arbitrarily many transitions.

This restriction uses the prime signs. For a single disjoint pair of required-bit lists the exact joint activation frequency below is a product. Coincident tests can destroy that law. At one shared bit, translating by $H$ makes activation mutually exclusive.

## Why almost opposite phases are necessary

The attained case already excludes the triple by [the fixed-number deletion bound](GILBREATH-EIGHT-NIM.md). Suppose the supremum is unattained. Arguing along a sequence violating (1), pass to a fixed subband of $[n^u,n^v]$ avoiding all boundaries and periods of the boundedly many residual runs as in the two-mask proof. There the signs are an arbitrary function of three Lucas tests $A,B,C$ and the residue modulo one dyadic $d$ below the band. As before, each mask needs a bit in every fixed internal power band. If one had none, it could be incorporated into a low periodic word on a smaller band and [the local two-mask exclusion](GILBREATH-TWO-MASKS.md#a-local-two-mask-exclusion) would apply.

**First possibility.** A pair has simultaneous zeros on intervals of length $\gg H$ inside $[H,4H]$ at three scales separated by fixed exponent gaps, all with internal power margins. Then on those intervals there is only one remaining test. Apply the three-interval argument of the two-mask proof, with the two absent tests frozen at zero. If the common zero intervals have length at least $cH$ for a fixed $0<c\le1$, split the remaining bits at $cH/8$ in place of $H/8$. This still leaves a bounded number of high-grid cuts. The remaining test has a bit between consecutive intervals and below the first one, so the same two different mixture weights result. This is impossible.

In particular, on a smaller fixed subband one may assume that the three lists of required bits are pairwise disjoint. Otherwise there would be coincident bits in arbitrarily many separated fixed subbands. Some pair would occur at three separated scales. By failure of (1), the intersection of its two zero halves on a period $2H$ has length at least $\epsilon H$, and a complete such interval fits in $[H,4H]$. More explicitly, start with seven disjoint fixed subbands with gaps. At least one must have no coincidence along a subsequence.

**Second possibility.** Work on that disjoint subband, increasing $d$ to a dyadic cutoff just above its lower endpoint and incorporating the lower bits of each test into the sign table. Ignore the bits above the band on a smaller fixed internal subband where they are constant. Each list changes at most once there before restriction, since all its high bits change on one grid of spacing at least the upper endpoint. A constant failed test would leave only two masks. Thus the retained tests above $d$ now have disjoint bit lists.

Write the table as a multilinear polynomial in the three Boolean inputs, with real coefficients periodic modulo $d$. Let $\mu_S$ denote the mean of its coefficient for the monomial on $S$. Two of the three singleton means have the same weak sign. Relabel them $B,C$, leaving $A$ as the test to suppress. Pass to a subsequence fixing that choice.

Start with twenty-five bits of $A$ in separated fixed internal power bands. At each chosen scale $H$ take an interval of length $H$ in $[H,4H]$ on which $A=0$. For both $B,C$ pass to limits of two quantities at each chosen scale.

1. The largest required bit strictly below $H/8$, divided by $H$, or zero if absent.
2. The length divided by $H$ of the longest subinterval where some required high test at or above $H/8$ fails, with length zero if none.

A positive first limit gives simultaneous zeros of the two masks on a macroscopic interval, since a complete zero half fits. A positive second limit does the same. For either quantity and either mask there are at most two such scales by the first possibility. Drop at most eight scales, retaining seventeen $H_0<\cdots<H_{16}$. At each retained scale, the two lists of high tests now pass on a common interval $I_H$ of length $\gg H$. Indeed they change at a bounded number of grid points, and every failing piece has length $o(H)$.

All low tests now have common dyadic period $P=o(H)$, the maximum of $d$ and twice their largest bit. Let $p,q$ be $2^{-s_B},2^{-s_C}$ with the counts restricted to $[d,H/8)$. On every full period and **at each fixed residue modulo $d$**, the two activation indicators are independent with means $p,q$. To prove it, choose the remaining digits of the input uniformly in increasing order. A required bit tests the new fair digit after the borrow from its own translation, already known from smaller digits. At most one list tests that digit. Hence the pass bits are independent despite the two different translations.

We spell out the unfinished-period estimate because low words can be longer than the desired prime discrepancy. Both high tests are constant on $I_H$ in the sense just described. The retained low tests are constant on integer intervals cut out by the two translated $d$-grids. Over each $d$-block these cuts partition the residues into at most three fixed arcs. For each arc and each Boolean pattern on $B,C$ the corresponding low word occurs on $I_{H_0}$. Indeed choose one residue in the arc and apply independence with $0<p,q<1$ at that first scale, using an entire period away from the ends. The pattern is unchanged throughout that arc in the chosen block. All subword sums of every such arc are therefore $O(E)$ with $E=H_0^{\beta+o(1)}$. The same holds for polynomial coefficients by the four-term inclusion-exclusion formula.

On any integer interval $J\subset I_H$ the sign sum is consequently
$$
 \lambda_H |J|+O\left(E+P W_H\right),\qquad
 \lambda_H=\mu_\varnothing+\mu_B p+\mu_C q+\mu_{BC}pq .            \tag{2}
$$
Here $W_H=|\mu_\varnothing|+|\mu_B|p+|\mu_C|q+|\mu_{BC}|pq$. The following small discrepancy lemma lets us use absolute values of the **whole means** even when large arc contributions cancel.

### Varying the low residue costs at most one over the entire gasket

Fix a product of some of the two tests and write $i=td+r$, $0\le r<d$. Across any interval of consecutive block indices $t$, changing $r$ alters the number of passing indices by **at most one**, independent of the number of required bits. Indeed each bit condition on $t$ is a semicircle in its own dyadic period. For increasing $r$, the beginning of each semicircle changes by zero or minus one, choosing integer lifts. There is at most one test per bit.

For the largest remaining test accepting $[a,a+R)$ modulo $2R$, compress the two endpoints $x$ of a half-open counting interval by
$$
 F_a(x)=a+R\lfloor(x-a)/(2R)\rfloor+
             \min\big((x-a)\bmod 2R,R\big).
$$
It increments by one precisely at accepted integers and maps those integers consecutively, preserving their residues modulo $R$. The smaller tests thus survive unchanged on the compressed interval. Repeat downward. Under the phase changes, each endpoint at each stage either stays fixed or decreases by one. Indeed $F_a$ is nondecreasing with unit steps and $F_{a-1}(x)=F_a(x+1)-1$. The final difference of endpoints is the count, proving the claim. A single bit and a singleton interval attain one.

**FINITE-EXACT illustration.** Run `python3 -B gilbreath_three_masks.py` in this folder. The [checker](gilbreath_three_masks.py) tests all disjoint pairs of bit lists in widths $2^k$, $1\le k\le 7$, every relative phase, each nonempty choice of phases to move by one, and every cyclic interval via the range of partial sums. Among 1,007,766 cases the maximum change is one at every width. At every width the coincident high bit with opposite phases gives zero joint activations.

To get (2), remove the two unfinished $d$-blocks for $O(E)$ and count on the fixed arcs above. For each monomial, its count on any arc differs from a reference count by at most one by the lemma, costing $O(E)$ in total. The reference count multiplies the signed integral over all arcs, hence $d$ times the corresponding mean. Its discrepancy is bounded by the full-period count, which is $P/d$ times the activation fraction $1,p,q$ or $pq$. This proves (2).

### A forced slope on one of the seventeen scales

The three unsigned groups are
$$
             |\mu_\varnothing|,\qquad
             |\mu_B|p+|\mu_C|q,\qquad |\mu_{BC}|pq .
$$
Each is the absolute value of its contribution to $\lambda_H$ by the choice of the singleton signs. Ignore identically zero groups. If none remain, (2) contradicts prime-sign oscillation. Otherwise the ratio of any later group in this display to any earlier one decreases by a factor at least two per scale. Indeed both $p$ and $q$ decrease by at least that factor because of the fixed intervening power gaps and the necessary bit in each. For the last ratio to the middle group, divide numerator and denominator by $pq$.

A given ratio lies in $[1/4,4]$ on at most five scales. With at most three ratios there is a scale among $H_1,\ldots,H_{16}$ where the largest group exceeds each other by a factor greater than four. Hence $|\lambda_H|\ge W_H/3$. Now $P=o(H)$ and $E$ is power smaller than $H^\beta$. Equation (2) gives exactly the forbidden nonconstant affine limit of the [two-weight proof](GILBREATH-TWO-MASKS.md#the-two-weights-cannot-both-cancel). This contradiction proves (1).

**Next step.** The [surviving arc argument](GILBREATH-SURVIVING-ARC.md) eliminates the near-opposite case too, sharpening both payment counts. A long odd plateau is still allowed.
