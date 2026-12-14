# Four copies are exceptional: exact margin bounds and the sharp flip length

The [weighted bridge matching for four copies](https://github.com/eliottcassidy2000/abstract-structures/blob/3b4d22c2ed63317ab116ef37f5f644ceae2782be/cards/marked-ray-escape/gilbreath-four-copy-bridge-matching-all-prices.md) uses a special fact: adjacent strict majorities cannot conflict. With eight copies that fact fails. The correct general rule uses both majority margins and the weakest edge of a balanced corridor. It gives exact small-radius interval decoding at equal prices for any fixed even number of copies. This is a parity-edit model, not a wall-height claim.

## Margin law and balanced paths

Take \(m\ge4\) even aligned copies. Undo the tentative alternating block twist on the observed bits so that the corrected bit for each column is common to the copies. For a strict-majority column \(i\), let \(u_i>0\) denote its margin (number of majority votes minus minority votes). Correcting against that majority costs \(a u_i\) beyond its sign floor; at a balanced column \(u_i=0\). The induced gap cost on each edge between successive columns has weight \(b|m-2d_i|\) beyond its floor, where \(d_i\) is their observed Hamming distance. Its favored XOR is \(1\) when \(d_i>m/2\). Cut edges with \(d_i=m/2\); they have constant cost. The two endpoint components are handled by the pinned two-state chain, since the physical wrap seams have a separate cost.

After gauging strict columns by their majority bits, two adjacent strict columns with margins \(u,v\) can favor the *opposite* XOR only if \(u+v<m\); the largest possible weight of such a conflicting edge is \(m-u-v\) in gap units. Their two minority sets have sizes \((m-u)/2,(m-v)/2\), so Hamming distance is at most \(m-(u+v)/2\) after the gauge, with equality for disjoint minorities. The bound is attained whenever positive. This explains the exact transition: it is zero for four copies with their smallest strict margins 2 and 2, but equals 4 for eight copies. In the latter case two disjoint three-element minorities are a literal example on only two columns.

In a balanced corridor with strict endpoints, the edge connecting the endpoints after eliminating its balanced bits prefers the XOR obtained by composing all its preferred relations. Its weight is the **minimum** of the physical weights in the corridor: consistent boundary bits allow all choices to hold, and inconsistent bits require at least one paid edge and can use just a weakest one. A free one-ended corridor can always follow its neighboring strict bit. An edge from a strict margin \(u\) to a balanced column has weight at most \(m-u\), since their Hamming distance lies in \([u/2,m-u/2]\). Thus a frustrated compressed edge, whether direct or through a corridor, always weighs at most \(m-2\).

## Exact interior recurrence and sharp radius

On the compressed chain let \(v_j\) be the gap weight of edge \(j\) if the all-majority assignment violates it, and minus that weight otherwise, after taking out the factor \(b\). Use \(v_{-1}=v_{\mathrm{end}}=0\) at free ends. Flipping a maximal interval of strict vertices \([i,j]\) improves the all-majority assignment by exactly
\[
 b(v_{i-1}+v_j)-a\sum_{k=i}^j u_k.
\]
Separate intervals require at least one unflipped vertex between them. This is an exact weighted interval rule, irrespective of whether a boundary edge is a corridor. One can evaluate it with prefix sums and a two-state recurrence; a path matching using *only* frustrated bridges is not sufficient to describe the edge set when \(m>4\).

At equal prices, no strictly profitable interval has length greater than \(m-3\): it pays at least twice its length, and can save at most \(2(m-2)\) on its two boundaries. Removing nonprofitable maximal intervals never hurts. The radius \(m-3\) is sharp. Choose disjoint minority sets \(U,V\) of size \(m/2-1\), and a balanced set \(Z\) of size \(m/2\) containing \(U\) and disjoint from \(V\). Use the observed column sequence
\[
    V^{\,r}\; Z\;U^{\,m-3}\; Z\;V^{\,r}, \qquad r\ge m-2 ,
\]
where a set indicates the locations of ones. Each corridor \(Z\) forces a frustrated edge of weight \(m-2\), since the edge to \(U\) has distance 1 and to \(V\) has distance \(m-1\). Each constant strict run has internal edge weight \(m\). The entire central run can flip and saves two units. A proper subrun would cross a weight-\(m\) edge and save at most \(m-2\); flipping a whole end run also cannot improve because of its length. Thus that exact size of interval is sometimes required. In particular eight copies can genuinely require five adjacent strict vertex flips; it is not a disguised single-vertex correction.

## The million-sign eighth-cut profile

On the first \(2^{20}\) odd-prime signs at \(B=2^{17}\), the [repeated-block replay](https://github.com/eliottcassidy2000/abstract-structures/blob/90d14022f92579d0ec932b456209e052cb5f962e/cards/marked-ray-escape/gilbreath-joint-edits-repeated-twisted-blocks.md) fixes the total counts. The following exact decomposition uses the formula above. “Direct” and “corridor” are the all-majority excess before flips; the endpoints are solved separately.

| Twist | Direct | Corridor | Endpoint excess | Optimal saving | Final joint penalty |
|---:|---:|---:|---:|---:|---:|
| 0 | 35,620 | 16,954 | 2 | 15,364 | 37,212 |
| 1 | 36,378 | 16,736 | 1 | 15,884 | 37,231 |

There are \(33,683\) tie-cut components. Thus at eight copies most of the pre-repair penalty comes from adjacent strict majorities, unlike the quarter-cut case where that channel is absent. Reproduce by forming \(s_i\) as the number of ones among the eight signs at column \(i\) after undoing the twist, and \(d_i\) as the number of ones among the eight physical gap bits across its internal edge. Break at \(d_i=4\). For two consecutive strict columns in a component take the parity of the predicates \(d>4\) along their intervening edges and the minimum of the \(|8-2d|\); compare the parity with the XOR of the two strict majorities. For an interior chain of \(n\) strict columns, set \(D[0]=0\), and for \(j=0,\ldots,n-1\) perform
\[
D[j+1]=\max\left(D[j],\ \max_{\max(0,j-4)\le i\le j}
       \big(D[\max(0,i-1)]+v_{i-1}+v_j-\sum_{k=i}^j u_k\big)\right).
\]
Sum \(D[n]\) over the interior components for the saving. Compute the at most two endpoint component excesses with the published two-state decoder; the \(m-1\) actual seam observations aggregate into a terminal cost, not a new internal edge. This recursion was also checked against the original joint edit totals by subtracting the separately computed minima.

## Archive routes

- [Projective carousel bounded deletion](../05-knowledge/results/nemenyi_even_carousel_projective_square_optimal_local_deletion_20261212.md): bound the best savings at the two endpoints before paying for the whole modified interval.
- [Ternary Pollock local factors](../05-knowledge/results/pollock_ternary_bad_primes_complete_local_product_20261210.md): distinct local obstructions must be retained through the product; small-copy absence of a defect does not prove global absence.
- [Pythagorean-hourglass audit](../04-computation/experiments/pythagorean_hourglass_20261025/audit/REPORT.md): test a claimed dimension jump on actual structures, here disjoint minority supports versus a genuinely tied corridor.
