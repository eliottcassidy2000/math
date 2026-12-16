# Two table rails with exact common landings after long odd ascents

Use the [marked eighth-wedge readout](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md), the [same-seed macro-edge](https://github.com/eliottcassidy2000/math/blob/f9091a44d83505bd3d821951c1844a04602b3194/research/collatz-marked-macro-edge-147-109-mirror.md), and the [typed ternary inverse residues](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/05-knowledge/results/triple_reentry_interfaces_20261103/TRIPLE_ATLAS.md#2-collatz-residues-135-modulo-six).

## The functional graph really has one distinct table size per outgoing arc

For n≥1 and ε=±1, give state (ε,n) the ordinary full-step outgoing arc and label it by the actual multiplication table of size m=4n+ε. The terminal table at m=1 is the zero table, with a loop at the marked zero; this does not claim positive orbits hit zero. The plus sizes are 1 mod 4 and the minus sizes 3 mod 4, disjoint. The arc source can be recovered from the complement of the inverse of 4, read in the central wedge cell. The minus rail begins 1→2, 2→1, 3→8, 4→2, with sizes 3,7,11,15. The ordinary plus cycle 1→4→2→1 has sizes 5,17,9 on the disjoint 1-mod-4 rail. The sizes 3,15,7 display that same plus cycle if one uses the alternate label 4n−1; they cannot simultaneously be distinct labels on the 1-mod-4 rail. The graph records the known cycles without assuming there are no others.

For an ordinary even step the new table size is (m+ε)/2; for an ordinary odd step it is 3m+2ε. **Every pair of successive full-step table moduli is coprime.** Hence no common nontrivial ring quotient can identify their squares. This is an exact obstruction to nesting consecutive windows by reduction, not an absence of usable overlap. Glue their product diagrams over the same integer multiplication coordinate xy, reducing its two views modulo m and m'. Equivalently both diagrams pull back to the table modulo mm' via CRT. The common integer coordinates and the marked central-cell extraction are provenance; the CRT diagram alone has no ordered Collatz height. For shortcut arcs, combining an odd step with its first halving gives the old size rule, and the gcd is at most three (it is one on even shortcut arcs).

## A common landing needs the same ternary suffix, not the same binary prefix

For a length-k shortcut word with s odd positions, indexed \(j_1<\cdots<j_s\) starting at zero, put \(B=\sum_i 3^{s-i}2^{j_i}\). Its actual images, as the legal input varies over one positive dyadic cylinder, have the shape
\[
 y=y_0+3^s q,\quad q\ge0,\qquad
 y_0\equiv\epsilon 2^{-k}B\pmod{3^s}.
\]
Thus two packets, possibly on different rails, have a common landing iff the named residue classes agree modulo \(3^{\min(s,t)}\), with the least feasible height selected above both starting endpoints. Further exact common landings form one progression. The residue can be read right-to-left as the signed sum of \(3^\ell 2^{-d_\ell}\), with \(d_\ell\) the clock distances to the last, penultimate, … odd steps. The \(d_\ell\) give a staircase of named columns. Looking modulo \(3^r\) keeps only the last r such columns, including their dyadic clocks; knowing only how many odd steps is not enough.

For the **same** nonempty-odd word on opposite rails, the output residues are negatives of a ternary unit, because only the last odd contributes to B modulo three. They cannot land together even after independently changing both valid source lifts. In contrast, extra halving time on one rail can re-align two unit residues: 2 generates the unit group modulo \(3^r\), since its order is \(2\cdot3^{r-1}\). The unique relative terminal delay in that cyclic group, not a generic matching of the two marginals, then specifies the common landing progression. This is why a ternary inverse tree must retain the clocks on its nonzero branches.

## The exact price of a long join after two pure ascents

Give each rail k≥1 consecutive odd shortcut steps. The marks can be written as \(n_+=2^k u-1\) and \(n_-=2^k v+1\); after those steps the landings are \(3^k u-1\) and \(3^k v+1\). Let the two rails then take a,b even steps respectively and meet at y. Necessarily and sufficiently modulo \(3^k\),
\[
 2^a y\equiv-1,\qquad 2^b y\equiv1,\qquad
 2^{|a-b|}\equiv-1\pmod{3^k}.
\]
Thus the **smallest relative delay is exactly \(3^{k-1}\)**. For completeness, \(v_3(2^d+1)=1+v_3(d)\) for odd d: when d is prime to three the geometric quotient at 2≡−1 is a unit, and cubing an integer x≡−1 mod 3 adds exactly one factor via \(x^3+1=(x+1)(x^2-x+1)\). An even d cannot give −1 even modulo three. Positivity does not change the optimum: take \(d=3^{k-1}\), \(a=d,b=0\), \(y=3^k+1\), \(v=1\), \(u=(2^d y+1)/3^k\). More generally any sufficiently large even \(y\equiv1\bmod3^k\) works with the corresponding u and v. Both runs have exactly k odd decisions before an even state. The delayed rail has already strictly dropped below its original seed at the meeting, while the other is still above its seed. Reversing the delays exchanges roles.

| initial odd steps k | relative even delay | + seed | − seed | common landing |
|---:|---:|---:|---:|---:|
| 1 | 1 | 5 | 3 | 4 |
| 2 | 3 | 35 | 5 | 10 |
| 3 | 9 | 4247 | 9 | 28 |
| 4 | 27 | 2173995791 | 17 | 82 |

With b=0, the two included histories can be made disjoint in **integer height** until their designated meeting. Express a height at any earlier time as an affine function of y by inverting the known remaining branches. Any suffix containing an odd step has strictly negative intercept on the plus rail and strictly positive intercept on the minus rail. If both suffixes contain no odd step, equality as affine functions would require identical remaining even lengths; with b=0 this is possible only at the endpoint. Thus every unwanted coincidence excludes at most one y, and the progression has infinitely many y. In the signed table graph the rails themselves are distinct; “meeting” means a genuine equality of the marked integer readouts, not equality of their differently signed table sizes.

This gives arbitrarily long actual joins, with a sharp ternary cost, after two rising odd runs. It provides no universal descent theorem: the two source marks are chosen by the packet rather than forced for an arbitrary given n.
