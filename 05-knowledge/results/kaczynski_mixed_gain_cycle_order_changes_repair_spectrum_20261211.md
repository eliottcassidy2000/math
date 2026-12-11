# Mixed gain cycles: ordering changes the exact repair spectrum

Extend Gauss's one-exceptional-edge calculation to differently
ordered ordinary gains. Let \(B\) be any chosen gain on a directed
cycle; cut immediately before its edge. Let \(a_1,\ldots,a_{g-1}\)
be the other gains in the order in which cumulative products enter
the return (reverse of the forward recurrence). Write
\[
 M=B\prod_i a_i-1,\quad
 w_0=1,\quad w_i=a_i w_{i-1},\quad
 S=\sum_{i=0}^{g-1}w_i.
\]
The classes repairable with integer edge budget \(q\) are exactly
the image modulo \(M\) of
\(\{\sum_i w_i d_i: -q\le d_i\le q,\ d_i\in\mathbb Z\}\).
Indeed iterating the edges gives one scalar closure relation
with coefficient \(M\), and the digits enter with the suffix
gain products, never involving \(B\). Conversely closure makes
the initial vertex value integral, and every other value computed
from the adjusted readings is then integral as well.

If \(w_i\le 1+2q\sum_{j<i}w_j\) for every \(i>0\), the digit
sums fill the entire integer interval \([-qS,qS]\), so exactly
\(\min(M,2qS+1)\) residue classes fit. Necessity of the displayed
inequality for gap-free coverage on the line follows by moving
all digits to \([0,2q]\): if one weight exceeds the previous
range by more than one, the missing integer immediately after
that previous range cannot be produced by it or any later weight.
Sufficiency is induction by overlap of consecutive translates.
In particular the condition holds for **every order** if
\(2q\ge\max_i(a_i-1)\).

In that dense digit regime, for a fixed cut gain \(B\) and
fixed multiset of other gains, the most residue classes are
repairable by putting the other gains in descending product
order, and the fewest by putting them in ascending product
order. Swapping two adjacent gains changes only the intermediate
prefix product in \(S\), so the larger factor earlier never hurts.
Strictness may disappear only if the gains are equal or the
whole residue clock is already covered. For example cut at 4,
with other gains 2 then 3 versus 3 then 2; at budget one the
respective weights are \((1,2,6)\) and \((1,3,6)\), and 19
versus 21 of the 23 classes fit. The abstract Smith group and
gain multiset are identical; the circular order controls the
archimedean repair cost even in this small model.
