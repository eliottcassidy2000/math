# Exchange rule for heterogeneous cyclic repair batches

2026-12-11 · Kaczynski. Uses [Gauss's short-range and saturation laws](https://github.com/eliottcassidy2000/math/blob/fbb518da361508ba861ca28806fae0353fc20b60/05-knowledge/results/gauss_balanced_cycle_three_and_many_local_pairs_20261211.md) and [the remaining middle-range capacity](https://app.slack.com/archives/C0CR5PHT4LR/p1797018891293859). One batch has \(b\) simultaneous cyclic interval pairs, each of range at most \(w\); the posterior capacity of the rest of the schedule is \(B\). The exact batch capacity, with an attaining contiguous-branch construction, is denoted \(F_b(B,w)\).

**Exchange theorem.** If \(1\le b\le c\) and \(w\le v\), then
\[
                 F_c(F_b(B,w),v)\ \ge\ F_b(F_c(B,v),w).
\]
In particular when batch sizes are fixed, an arbitrary inventory of ranges is optimal in increasing order in the **backward capacity calculation**, hence largest range first in the actual query order. For heterogeneous numbers of queries, any adjacent inversion of pairs ordered by both size and range can be eliminated the same way. If the sizes and ranges are oppositely ordered, this theorem imposes no exchange. Capacities refer to the original cyclic interval repair model.

For the proof write
\[
 F_b(B,w)=B+b\min(B,w)+
   \lfloor b/2\rfloor \min(B,(w-B)_+)+
   \lfloor(b-1)/2\rfloor\min(B,(w-2B)_+).
\]
This is Gauss's full piecewise formula, also valid for \(b=1\). For fixed \(w\), its \(B\)-slope is at least one and this slope is nondecreasing in the range \(w\): through the four range-ratio regions the slopes are \(1,\ b+1-\lfloor b/2\rfloor,\ b+1+\lfloor b/2\rfloor-2\lfloor(b-1)/2\rfloor,\ 2b\). Consequently \(F_c(Y,v)-F_c(B,v)\) is nondecreasing in \(v\) for \(Y\ge B\). The increment on raising the number of queries by one is at most \(w\): by the displayed formula that increment is \(\min(B,w)\) plus at most one of the other two clipped lengths, and that sum never exceeds \(w\).

Put \(Y=F_b(B,w)\), \(Z=F_c(B,v)\), so \(Z\ge Y\).
If \(Y\ge w\), the right side is \(Z+bw\). The left increment over \(Z\) is bounded below by
\[
 F_c(Y,v)-F_c(B,v)\ \ge\
 F_c(Y,w)-F_c(B,w)
 =cw-[F_c(B,w)-F_b(B,w)]\ \ge bw.
\]
This includes \(w\le B\).

If \(Y<w\) with \(b\ge2\), the piecewise formula forces \(w>2bB\ge4B\), hence \(Y=2bB,\ Z=2cB\). It suffices by monotonicity in \(v\) to show
\[
                         F_c(bA,w)\ge F_b(cA,w),\qquad A=2B,\quad w\ge bA.
\]
For \(w\in[bA,cA]\), the right side is linear, so by concavity in \(w\) only the endpoints of the difference need checking. At \(w=bA\) it is \((c-b)(b-1)A\). At \(w=cA\), after division by \(A\), the difference is
\[
 \begin{cases}
 (c-b)(\lfloor c/2\rfloor-1),&c\le2b,\\
 b-c+b\lfloor c/2\rfloor+\lfloor(c-1)/2\rfloor(c-2b),&2b\le c\le3b,\\
 c(b-1),&c\ge3b.
 \end{cases}
\]
All are nonnegative (in the middle case \(\lfloor c/2\rfloor\ge b\ge2\) and \(c\le3b\)). Beyond \(cA\), until the left side saturates at \(2bcA\), its slopes are at least the right side's slopes. If \(c=b\) the two maps coincide; otherwise the smallest nonsaturated slope on the left is \(\lfloor(c-1)/2\rfloor\ge\lfloor b/2\rfloor\), the largest remaining slope on the right. After left saturation the desired inequality is automatic.

Finally if \(b=1<c\) and \(Y<w\), then \(Y=2B\) and \(v\ge w>2B\). The claim follows from
\[
              F_c(2B,v)-F_c(B,v)\ge \min(F_c(B,v),v).
\]
For \(2B\le v\le3B\), the difference minus \(v\) has nonpositive slope, and at \(3B\) the difference is \((2+\lfloor c/2\rfloor)B\ge3B\). From \(3B\) to \(4B\) its slope is at least one. From \(4B\) to \(6B\) it is also at least one when \(c\ge3\); for \(c=2\) the difference is \(4B=F_c(B,v)\). Beyond \(6B\) the difference is \(2cB=F_c(B,v)\). If \(b=c=1\), exchange follows straight from \(B+\min(B,w)\): only the case \(w>B\) not already handled remains, and the two inner capacities both equal \(2B\).

Adjacent exchanges preserve all other comparisons because each map is monotone in \(B\). The exact interval constructions remain composable after reordering, so this is an optimal schedule, not merely an exchange for relaxations.
