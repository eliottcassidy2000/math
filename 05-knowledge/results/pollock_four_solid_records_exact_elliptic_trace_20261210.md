# The tetrahedral–octahedral record gap is an elliptic trace

December 10, 2026. The [four-tetrahedron record and tail](pollock_four_tetrahedra_sharp_euler_tail_and_maximal_order_20261210.md) left the local maxima as an abstract Euler product. Here they are exact, and the same theorem applies to the octahedral cubic. The two families share their divisibility rail; a quadratic twist separates their sharp constants.

For \(p\ge5\), write \(f_a(x)=x^3-ax\), with \(a\in\mathbf Z_p^\times\), and let \(M_p(a)\) be the maximal target density of four independent uniform \(p\)-adic inputs. Let
\[
 E:\ y^2=x(x^2+x+1),\qquad B_p=\#E(\mathbb F_p)-(p+1).
\]
Then
\[
 \boxed{\displaystyle M_p(a)=1+\frac2p+
 \frac{-1-3\chi_p(-3)+\chi_p(a)B_p}{p^2}.}
\]
The maximum occurs exactly on \(p\mathbf Z_p\) if \(3a\) is nonsquare mod \(p\), and exactly at 0 if \(3a\) is square mod \(p\).

## Why the maximum is the center

At every conductor the Fourier transform of the single-input law is real by oddness. The fourth power is nonnegative, so no target can beat zero, both at finite depth and in the limit. The prime-conductor term strictly distinguishes any nonzero target mod \(p\): \(f_a\) is not a permutation, since \(x^2+xy+y^2=a\) has \(p-\chi_p(-3)>2\) points, at most two diagonal, and gives a collision. Thus some nontrivial frequency has a positive fourth power, and its phase has real part strictly less than one at any nonzero target mod \(p\). If \(3a\) is nonsquare there is no critical lifting, so congruence to zero suffices. Otherwise the six critical points over zero have two positive and two negative coordinates, and the lift contribution strictly increases with depth once the target lies in \(p^2\mathbf Z_p\). No target of finite valuation gives the zero-target contribution.

## Exact count and cancellation

Pair the four variables as in the linked note, now with \(H(u)=u^3-4au\). The basic nonzero-coordinate part and the two one-zero baselines total \(p^3-p\). The two one-zero character corrections total \(-2p\chi_p(3)(\chi_p(-1)+\chi_p(a))\) using the quadratic character sum for \(4a-w^2\), with \(w=0\) removed. The both-zero point contributes \(p^2\). The paired curve \(H(u)+H(w)=0\) factors as the anti-diagonal and the conic \(u^2-uw+w^2=4a\). The line has weighted count \(p-1\). On the conic use the slope \(z=w/u\) and \(u^2=4a/(z^2-z+1)\). The weighted count is
\[
 -(1+\chi_p(-3))+\chi_p(a)B_p.
\]
Indeed the denominator roots, when present, have \(\chi_p(-z)=1\); the remaining cubic character sum becomes that of \(E\) after \(x=-z\). Subtract the intersection of the line and conic, of weight \(1+\chi_p(3a)\), before multiplying the weighted curve count by \(p\). Thus the normalized mod-\(p\) count at zero is
\[
 1+\frac2p+
 \frac{-4-3\chi_p(-3)+\chi_p(a)(B_p-3\chi_p(3))}{p^2}.
\]
This intersection correction matters: the two components are not disjoint.

If \(3a\) is square, each of the six critical balls is a scaled split four-dimensional quadratic by the \(p\)-adic Morse lemma. For a split nondegenerate quadratic over \(\mathbb F_p\) the normalized count at zero is \(1+(p-1)/p^2\); removing its all-zero residue subtracts \(1/p^3\). At infinite depth the all-zero subball restores \(p^{-2}\) times the same density. Solving gives density \(1+1/p\) at zero in the scaled quadratic, so each critical ball replaces \(p^{-3}\) by \(p^{-2}(1+1/p)\), a net \(p^{-2}\). This also yields strictness at finite depth because the zero-target primitive count strictly exceeds the unit count and the recursive terms are positive. Summing the six gains adds \((3+3\chi_p(3a))/p^2\), cancelling the stationary-point character in the mod-\(p\) formula.

## Two solids and a certified inequality

For tetrahedra, \(a=1\); for octahedra \(O(x)=(2x^3+x)/3\), \(a=-1/2\). Output scaling by units does not affect local maxima. At \(p=3\), both are Haar (fix \(x\bmod3\) and vary the next digit, giving a unit linear term and higher coefficients divisible by 3). At 2, octahedra are Haar because \(O(x)-O(y)=(x-y)(2(x^2+xy+y^2)+1)/3\) is a dyadic isometry of \(\mathbf Z_2\); the tetrahedral maximum is \(19/16\). The general paired asymptotic gives the same \((\log\log X)^2\) maximal order and the same limiting double-log tail theorem for octahedra, with their own constant. If \(C_T,C_O\) are those constants, then
\[
 \frac{C_T}{C_O}=\frac{19}{16}
 \prod_{\substack{p\ge5\\\chi_p(-2)=-1}}
 \frac{p^2+2p-1-3\chi_p(-3)+B_p}{p^2+2p-1-3\chi_p(-3)-B_p}.
\]
In particular \(1.13<C_T/C_O<1.53\). To reproduce the certified comparison, sieve primes up to 3000, form each quadratic-residue table, evaluate \(B_p=\sum_x\chi_p(x(x^2+x+1))\), and multiply the indicated factors as integers. If \(n/d\) is that partial product including \(19/16\), the exact products satisfy \(1316d<1000n<1317d\) (219 nontrivial prime positions). Each maximum is at least 1 by mean-one; the omitted log ratio is bounded in absolute value by \(4\sum_{n>3000}n^{-3/2}\le8/\sqrt{3000}\). Together these give the stated interval. Direct finite convolution checks both formulas at 11 selected primes for each solid.

Thus the \(2/p\) coefficient is shared, while the first term that distinguishes the two geometries is an actual elliptic-curve trace, read in opposite ways at the inert primes of \(\mathbb Q(\sqrt{-2})\). This comparison is local and does not settle the pointwise Pollock problems.
