# Decimal reversal distinguishes two lifts of the Chan–Pak gap cycle

The prior [odd-coordinate work](../session332_hidden_digits_and_arithmetic_diamonds_20261114/ODD_COORDINATE_PREDECESSORS.md) uses \(e=(H-1)/2\) and \(m=(H+1)/2=e+1\). Consequently the same exceptional heights \(7,21\) have addresses \(3,10\) in the \(e\)-chart and \(4,11\) in the \(m\)-chart. The base-ten flip \(4\leftrightarrow9\) is **not** that change of chart: the address 9 gives \(H=17\), not 21. It instead produces a useful test of how many digits of the already-known gap cycle a number copies.

## The reversal 49 ↔ 94

Use the established inverse-greedy rule on \(m\) coprime to 3: choose the least \(k\ge0\) for which \(2^k m\equiv2,5\pmod9\), and send \(m\mapsto(2^k m+1)/3\). For \(m=4\) the exact itinerary is \(4\xrightarrow{3}11\xrightarrow{0}4\). In the \(e\)-chart this is \(3\to10\to3\); in heights it is \(7\to21\to7\). This is an arithmetic rule, not ordinary Collatz or a tournament-preserving map.

Simply replacing 4 by 9 leaves the unit domain. Instead ask for the smallest positive address ending in 9 that **keeps the same first decision** as 4. The exponent 3 requires \(m\equiv4\pmod9\); adding 5 changes the units digit to 9 but fails the congruence. The smallest permissible increment is 45, giving **49**. Reversal gives **94**, and \(94-49=45=9(9-4)\), so casting out nines cannot distinguish them, yet their second decisions differ:

| Start \(m\) | First step | Second step | Copies the whole first gap return? |
|---:|---:|---:|:---:|
| 4 | \(11\) with \(k=3\) | \(4\) with \(k=0\) | yes |
| 49 | \(131\) with \(k=3\) | \(44\) with \(k=0\) | yes |
| 94 | \(251\) with \(k=3\) | \(335\) with \(k=2\) | no |

In height coordinates the two normal-sized examples are \(97\to261\to87\) and \(187\to501\to669\). No claim of physical arcs between those heights follows. The identity \(49=7^2\) is an extra arithmetic coincidence of the *address*, not a relabeling of height 97.

This loss of one decision is exact. Writing \(m=4+9t\) forces the next address to be \(11+24t\), and its branch is 0 precisely for \(t\equiv0,2\pmod3\). The mod-9 checksum has forgotten the digit deciding between the two lifts. For 49 the quotient is \(5\equiv2\); for 94 it is \(10\equiv1\). Among the other two-digit reversals of sum 13, both 58 and 85 pass, whereas 67 fails and 76 passes. Reversal itself is neither an acceptance rule nor a failure rule.

## Least decimal address that shadows r returns

For \(r\ge1\), the smallest positive address ending in 9 which follows \(r\) consecutive copies of the gap itinerary \((3,0)\) is
\[
m_r=
\begin{cases}
4+5\cdot9^r,&r\text{ odd},\\[2pt]
4+15\cdot9^r,&r\text{ even}.
\end{cases}
\]
It follows **exactly** \(r\) copies, not \(r+1\). In particular the first two values are 49 and 1219. The corresponding height labels are \(2m_r-1\).

To verify the formula, after one legal return \(m-4\) is multiplied by \(8/9\). For another return that new displacement must be divisible by 9, forcing another factor of 9 in the original displacement. Iterating, the inherited criterion is \(m=4+9^r t\) with \(8^{r-1}t\equiv0,2\bmod3\); all earlier second decisions are automatic once the next factor of 9 is present. Positivity forces \(t\ge0\). The last decimal digit is 9 if and only if \(t\equiv5\bmod10\), since \(9^r\equiv\pm1\bmod10\) and \(5=-5\bmod10\). If \(r\) is odd, the least such \(t\) is 5 and it works. If \(r\) is even it fails, and the next, 15, works. Neither \(t\) is divisible by 9, so neither can shadow another return. In particular **81 is the first necessary power-of-9 modulus for two full returns**, with an additional mod-3 guard as above; **1089 is divisible by 9 but not by 81**. The value 1089 can do useful things in [the metagraph seam](../metagraph_1089_dual_seam_profiles_20261202/README.md), but supplies only one of these two required factors of 9.

This complements the [same-source casting-nines theorem](../metagraph_casting_nines_four_vertex_20261202/README.md). There the erased information is an entire physical branch with multiplicity 9; here it is the next branch decision in a specific arithmetic return. Neither checksum certifies that an exact Chan–Pak target is realized.
