# Exact balanced-array mass for unequal axis lengths

This extends [the equal-level mass law](https://app.slack.com/archives/C0CR5PHT4LR/p1796916027113369) and [the odd equality structure](https://app.slack.com/archives/C0CR5PHT4LR/p1796916082871969). The full unequal profile has a simple cost: only the parity of the maximum and the number of axes that attain it matter, apart from one infeasible binary exception.

Let \(n\ge3\), and consider an \(\mathbb F_p\)-array with zero line sums in every coordinate. The mass is the sum of the least nonnegative integer representatives. Require exactly \(L_i\ge2\) occupied levels on axis \(i\), let \(L=\max_iL_i\), put \(t=\#\{i:L_i=L\}\), and write \(B=p2^{n-2}\). Then the exact minimum is
\[
\begin{cases}
LB,& L\text{ even or }t\le2,\\
(L+1)B-p2^{n-t},& L\text{ odd and }t\ge3.
\end{cases}
\]
The exception is \(p=2\), \(L\) odd, and all other lengths equal to two: no such nonzero array exists. For instance the four-dimensional profiles \((5,5,4,3)\), \((5,5,5,3)\), and \((5,5,5,5)\) cost \(20p,22p,23p\), respectively.

## A partial three-level lemma

In a balanced \(m\)-dimensional array, \(m\ge2\), if at least \(s\ge2\) specified axes have at least three levels, its mass is at least \(p(2^m-2^{m-s})\). For \(m=2\) this is the three-row-times-\(p\) bound. For the general argument slice along one of the specified axes, with minimum slice mass \(C=p2^{m-2}\). Four nonzero slices already cost \(4C\), and with three slices, two nonbinary slices also cost \(4C\), because a nonbinary slice has at least three subslices on one axis and costs at least \(3C/2\). A minimum slice is an alternating binary box: every axis must have exactly two levels and the line sums fix the signs. The one-dimensional slices when \(m=2\) are covered by the direct bound above.

In the remaining case, two of three slices are minimum binary boxes and the third is their negative sum. In every other specified direction the two boxes' level pairs must differ, or the third slice could never create a third level there. Thus they intersect in at most \(2^{m-s}\) cells. The third slice has mass at least \(2C-p2^{m-s}\): balance under negation preserves the mass (every nonzero line has sum a multiple of \(p\) and one can also pair the coefficients in each box), and taking a least residue costs at most one \(p\)-unit per overlapping cell. More directly here expand the *negatives* of the two boxes first, each of mass \(C\), and add them cellwise. This proves the lemma.

## Why the maximum has a parity cost only when three axes tie

Choose a leading axis of length \(L\). Every slice has mass at least \(B\). If all \(L\) slices are binary boxes and two trailing axes also have \(L\) levels, every level on each of those trailing axes occurs exactly twice: there are \(2L\) appearances and cancellation requires at least two at each level. Two slices sharing a level on one saturated trailing axis must agree in all their other level pairs, because their restrictions cancel there. They have both levels of the second saturated axis in common, so that axis also identifies them as the unique pair and forces their first pairs to agree. The slices therefore pair up, impossible for odd \(L\).

At a cost below \((L+1)B\), there is at most one nonbinary slice. If it has only two levels on some saturated trailing axis, the same appearance argument gives exactly two appearances at every level there. Both restrictions of the exceptional slice would cancel the restrictions of a unique binary slice each, and hence would themselves each cost \(B/2\); this would make the exceptional slice binary. Thus that slice has at least three levels on each of the \(t-1\) saturated trailing axes. The partial three-level lemma gives it mass at least \(2B-p2^{n-t}\); the other \(L-1\) slices charge \(B\) each. This proves the desired lower bound when \(t\ge3\) and \(L\) is odd.

## Constructions with the exact unequal lengths

* **Even \(L\):** use \(L/2\) alternating \(n\)-boxes with disjoint pairs on the leading axis. On each other axis their arbitrary pairs can have union any size from 2 to \(L\), independently, by adding up to two fresh values per pair.
* **Odd \(L\), at most two maxima, with a nonbinary trailing axis:** use a three-slice component. On one distinguished trailing axis take the three edges of a triangle as successive two-point differences whose sum vanishes. Tensor each with the same binary differences in all other trailing directions. If a trailing axis has length \(L\), choose it as the distinguished one; otherwise choose any of length at least three. The remaining \(L-3\) leading levels are filled by disjoint pairs of cancelling binary slices. The distinguished axis allows every union size from 3 to \(L\); each other trailing axis allows every union size from 2 to \(L-1\).
* **Odd \(L\), all trailing lengths two:** the array factors as one leading vector times fixed binary differences. The leading vector must have \(L\) nonzero entries summing to zero. In odd characteristic use \(1,1,-2\) and opposite pairs; in characteristic two odd \(L\) makes it impossible. Each slice has mass \(B\).
* **Odd \(L\), \(t\ge3\):** start with two alternating \(n\)-boxes. They share one level on each of the \(t\) saturated axes, and use the same two levels on every other axis. Their intersection is a \(2^{n-t}\)-cell subface. Choose opposite signs there, saving exactly \(p\) mass per shared cell, with the three occupied levels on each saturated axis still visible. Use \((L-3)/2\) additional boxes with entirely fresh pairs on saturated axes and with any needed union sizes on the remaining axes. Leading separation prevents unintended cancellation. The resulting mass is exactly \((L+1)B-p2^{n-t}\).

This is an exact array theorem before imposing Frobenius. It applies to the raw support profile of a ghost slice but does not assert that a minimizing slice is compatible with a prescribed time action.
