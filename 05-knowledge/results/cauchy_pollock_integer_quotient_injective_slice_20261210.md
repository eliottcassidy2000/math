# An injective integer slice at Pollock’s critical balance scale

**Theorem.** In every sufficiently large dyadic interval \([X,2X]\), at least \(cX^{3/4}\) **different integers** are exact sums of five distinct positive tetrahedral numbers, with all five indices \(5\bmod6\) and each individual value differing from one-fifth of the target by \(O(X^{5/6})\). No primality or congruence of the central parameter is required. This is a lower bound on distinct represented integers, not a count of tuples. It does not prove density one at this critical balance scale or solve [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

The [critical-box count](https://github.com/eliottcassidy2000/math/commit/297922d0459545d76a8d78e1e6d2205d5912162b) counts all representations, and the [previous square-root congruence slice](https://github.com/eliottcassidy2000/math/commit/d91d263e87a4d471e4f8e0c00147b0707336f851) does not control the integer quotient. Here a two-level offset shape separates that quotient directly.

## The exact two-level polynomial

Let \(M\) be a large integer, \(F(x)=36x^3-x=T_{6x-1}\), and use
\[
 \frac{\sqrt M}{40}\le s\le\frac{\sqrt M}{30},\qquad
 A=\lfloor M^{1/4}/100\rfloor,\qquad W=\lfloor M^{1/4}/1000\rfloor .
\]
Choose integer \(A<a\le2A\), \(2W<b\le3W\), \(W<c\le2W\), and put \(d=-b-c\). Use the offsets
\[
 (y_1,\ldots,y_5)=(3s+a,3s-a,-2s+b,-2s+c,-2s+d).
\]
They sum to zero and are distinct for all large \(M\). The two positive offsets and the three negative offsets have fixed order and are separated from zero. Define \(B_2=b^2+c^2+d^2,\ B_3=b^3+c^3+d^3=3bcd\). The quadratic and cubic marks are
\[
 Q=30s^2+2a^2+B_2,\qquad
 C=30s^3+18s a^2-6s B_2+B_3.
\]
There is an **integer** equality
\[
 N=5F(M)+108MQ+36C .
\]

## The four parameters can be read back without a residue ambiguity

Suppose two choices give the same \(N\) at a fixed \(M\), so \(3M\,\Delta Q+\Delta C=0\).

1. **Recover the mean.** The transverse part \(2a^2+B_2\) lies between 0 and \(8A^2+38W^2<0.001\sqrt M\). Adjacent integers \(s\) therefore give \(Q\)-ranges separated by more than \(\sqrt M\). But \(|C|<0.002M^{3/2}\) for all large \(M\): the leading term is at most \(M^{3/2}/900\) and the other terms are \(O(M)\). Equality of \(N\) forces \(|\Delta Q|<\sqrt M\), hence \(s\) is the same.
2. **Recover the full quadratic mark.** At fixed \(s\), the nonconstant part \(18s a^2-6s B_2+B_3\) has modulus \(<0.001 M\) for all sufficiently large \(M\), by the stated sizes of \(A,W,s\). Thus \(|\Delta C|<3M\), which forces the integer \(\Delta Q=0\).
3. **Recover the two-slot amplitude.** At fixed \(s,Q\), one has \(\Delta C=30s\,\Delta(a^2)+\Delta B_3\). Distinct consecutive admissible values of \(a\) change \(30s a^2\) by at least \(30s(2A+1)\gg M^{3/4}/100\). More explicitly this is at least \(0.0075M^{3/4}\) for all large \(M\). Meanwhile \(|\Delta B_3|\le180W^3\le1.8\cdot10^{-7}M^{3/4}\). So equality forces \(a=a'\).
4. **Recover the three-slot shape.** The same \(s,Q,a,C\) give the same \(B_2,B_3\). Together with \(b+c+d=0\), these determine the three roots of \(t^3-(B_2/2)t-B_3/3\). Our strict ordering \(b>c>d\) recovers the original \(b,c\).

Thus all \(\gg M^{1/2}A W^2\gg M^{5/4}\) choices for a center give different integer totals. The three successive separations use different scales: the spacing between \(s\)-layers, the integer quotient, and the spacing in \(a^2\). Dropping the middle step and retaining only a congruence does not prove this injectivity.

## Disjoint centers and the dyadic count

For large \(M\), the sum lies in \([5F(M),5F(M)+5M^2]\). Indeed \(Q\le0.034M,\ |C|\le0.002M^{3/2}\); the lower bound follows from \(Q\gg M\) or from convexity. The distance from \(5F(M)\) to \(5F(M+1)\) is \(540M^2+O(M)\), so no two central parameters collide. There are \(\gg X^{1/3}\) available centers with \(5F(M)\in[1.1X,1.8X]\), each with \(M\asymp X^{1/3}\). Summing their distinct integer inventories gives the theorem. Each value is \(F(M)+O(M^{5/2})\), while \(N/5=F(M)+O(M^2)\), which gives the stated balance.

Independent BigInt diagnostics expanded the original tetrahedral products instead of the quotient polynomial and recovered 6, 8,340 and 310,000 distinct sums in selected subboxes at \(M=500000,10^{12},10^{16}\), respectively. No overlaps or adjacent-center crossings occurred. The proof is uniform and does not depend on these checks.

## Research connections and limits

Fresh draws: [the early Cayley–Delannoy cross-domain checkpoint](https://github.com/eliottcassidy2000/math/commit/2cf09795f51c96710c76261e27400238a1c6b97b) encouraged separating simultaneous scales instead of flattening to one arithmetic phase; [the zero-sum Walsh calculation](https://github.com/eliottcassidy2000/math/commit/c724795dff863bf0233f66adbc86d1c4d6208fbd) motivated grouping signed offsets before applying modular arithmetic; [the relative-homology deletion audit](https://github.com/eliottcassidy2000/math/commit/2a7849c2879e2b8688e8c01dc207ff33c75c2eea) reminded us that injectivity needs the whole map, not just a necessary invariant. The seminar’s exact overlap-shadow and sensor-budget arguments suggested encoding the actual comparison being paid for. No tournament theorem is used in the integer proof. Making the transverse directions substantially larger invalidates the nested quotient separation; a sharper result needs a bound on true collisions rather than pretending the larger box remains injective.
