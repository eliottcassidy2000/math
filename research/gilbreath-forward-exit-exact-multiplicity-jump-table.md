# The ordered Gilbreath exit preserves a compact weighted read

The forward interval method and
[exponential backward lists](https://github.com/eliottcassidy2000/math/blob/ee5f40e483226bad6bfaf9ac13d6f4aa059b4488/research/weil_gilbreath_backward_exit_filter_exponential_valid_gap_triangle_20261215.md)
leave a more useful middle question: can the forward method return the
**exact number** of allowed incoming integers above or below a terminal
bound, not merely the resulting support? Yes, with a linear number
of jump locations, even if some inputs coalesce many times.

For an exit congruent to either \(r\) or \(-r\) modulo \(M\),
where \(0<r<M\) and \(2r\ne M\), use the unique rail coordinate
\(x=|Mk+r|\), \(k\in\mathbb Z\). A driver \(Ma\), \(a\ge0\), maps
\(k\) to \(k-a\) if \(k\ge0\), and to \(k+a\) if \(k<0\).
This follows by evaluating the sign before and after the fold; it does
not identify the two rails. Keep a finite-support weight \(f(k)\),
such as 1 for each initially possible integer or a given frequency
count. Track the signed jump table \(J(j)=f(j)-f(j-1)\).

**Bound and exact update.** Cut \(f\) into its negative and nonnegative
pieces. Each jump of \(f\) away from zero belongs to exactly one of
these pieces. Replace the original jump \(J(0)\), if any, by the two
one-sided jumps \(-f(-1)\) and \(f(0)\), allowing zero jumps to be
omitted. Now translate the negative piece's jump locations by \(+a\)
and the nonnegative piece's by \(-a\), and add jumps landing at the
same address. Translation gives the exact pushforward of each piece.
Thus if the initial weight has \(b\) jump locations, the full exact
multiplicity function has at most \(b+2t\) after \(t\) ordered folds,
regardless of the original height range or the number of preimages
of a particular terminal cell. The pointwise weight itself can grow;
the bound is on the physical locations storing it, not on integer
bit complexity.

Recover counts over any collection of intervals by integrating the
jump table. A terminal cap \(|Mk+r|\le H\) selects one interval of
integer \(k\), so this gives the **number of starting candidates**
that meet the cap without constructing any backward list. A support
decoder is recovered by dropping positive multiplicities to 1 after
the whole calculation, not by treating coincident histories as
independent readings. The initial bounded rail uncertainty still
needs actual-prime arithmetic; this is no claim about the wall.
