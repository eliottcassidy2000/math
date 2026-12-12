# A recursive factorial upper bound for compatible cycle orders

2026-12-12. [Euler's compatible cycle-order families](https://app.slack.com/archives/C0CR5PHT4LR/p1797040510685929)
use inflation for a lower bound. There is a dual **upper**
recursion from decomposing by contiguous block supports.
As in the [three-arc rule](kaczynski_erdos40_optimal_cycle_tile_three_arc_compatibility_20261212.md),
cut the circle immediately after one fixed edge label. Its
remaining \(n\) labels are linearly ordered. Two orders clash if
two adjacent nonempty intervals in one occur as adjacent
intervals in the other in reverse order, with the same two
sets of labels. This is exactly the shared reversed
three-arc partition, taking the arc containing the fixed
closing label as the complement of the two intervals.

Write \(f(n)\) for the maximum compatible family of these
**oriented** orders, with \(f(0)=1\). For \(b\ge2\), let
\(n=bq+r\), \(0\le r<b\). Then
\[
 f(n)\ \le\
 \frac{n!}{q!(b!)^q r!}\ f(q) f(b)^q f(r).
\]
To prove this, partition positions into \(q\) consecutive
full blocks of size \(b\) and a final block of size \(r\).
Classify orders by the unordered supports of their full
blocks and the distinguished support of their final block.
There are exactly the displayed multinomial number of
classes. In a fixed class, the quotient words on the \(q\)
full block labels are compatible: a reversed pair of
adjacent unions of whole blocks in the quotient gives the
same clash in the original words. In addition, the induced
orders on the elements of any fixed full block form a
compatible family, even when that block is in different
positions: a clash within the block is a clash within the
original words. The same applies to the final block.
Specifying the quotient and every internal word determines
the original word. Multiplying the resulting bounds gives
the recursion without any independence assumption.

Let \(s_b(n)\) be the base-\(b\) digit sum. Iterating, and using
\(f(r)\le r!\), gives the uniform bound
\[
             f(n)\le n!
             \left(\frac{f(b)}{b!}\right)^{(n-s_b(n))/(b-1)} .
\]
For example [Euler's exact seven-gap count](https://app.slack.com/archives/C0CR5PHT4LR/p1797040458437529)
\(f(7)=8\) yields \(f(n)\le n!\,630^{-(n-s_7(n))/6}\).
This is an upper bound paired with the inflation lower
bounds, not a claim of an exact asymptotic. The block count
is the upper-bound counterpart to keeping all sub-bands
as independent choices in the [Rule 30 rim factorial proof](shannon_rule30_multiscale_factorial_no_loglog_20261212.md):
all internal orders are retained, but the coarse supports
and orientations must still agree.
