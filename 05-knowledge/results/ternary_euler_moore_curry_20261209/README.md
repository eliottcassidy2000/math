# Currying Euler factors through odd Moore covers and marked arithmetic returns

This extends [the prior curried Euler–Zeckendorf and Jacobsthal work](../euler_curried_zeckendorf_period_doubling_20261209.md), [the pentagonal Moore/Collatz transport](../pentagonal_moore_collatz_tournament_20261209/README.md), [the Zeckendorf tournament ribbon](../zeckendorf_aliquot_permutohedron7_20261130/README.md), and [the square-sum ternary splice](../ternary_ferrers_square_sum_splice_20261209/README.md). The new exact links are (i) a determinant on the new modes of an odd-cycle cover, (ii) a different nested Moore tower made from Fibonacci cutoffs, (iii) a nonlinear isometry for the odd Collatz branch, and (iv) positive words selecting each lift of a marked Berggren slope. These are different operations, even when their three labels agree.

## 1. The ternary Euler factor is a cover determinant

Write \(P_m\) for the permutation of the \(m\)-address clock that advances one site. For odd \(m\ge3\) its unoriented circle is a degree-two Moore graph, since its diameter is \((m-1)/2\). Use the singleton permutation, not a simple Moore graph, for \(m=1\). The projection \(C_{3m}\to C_m\) is a three-sheet connected odd cover. In its complex permutation space the vectors constant on fibres carry \(P_m\). The complement divides into the two nontrivial deck sectors with characters \(\omega,\bar\omega\) for \(\omega^3=1\). Advance \(m\) steps: it acts as the respective deck character on each. Each sector has a cyclic length-\(m\) shift with that return scalar. Therefore
\[
 \det(I-xP_{3m}\mid\text{new sectors})
 = (1-\omega x^m)(1-\bar\omega x^m)
 = 1+x^m+x^{2m}.
\]
Equivalently this is \((1-x^{3m})/(1-x^m)\). It is the determinant of the two **new** sectors, not the number of local graph neighbours.

A precise currying is
\[
 (p,j)\longmapsto \bigl[s\longmapsto D_{p,j}(s)=1+p^{-3^j s}+p^{-2\cdot3^j s}\bigr].
\]
At fixed prime, compose the cover levels; at fixed level, multiply over prime coordinates. Absolute convergence on \(\Re s>1\) permits switching the order. The latter section is \(\zeta(3^j s)/\zeta(3^{j+1}s)\), a rescaled cubefree Euler product. The former is the geometric series in the prime exponent. For a Dirichlet character \(\chi\bmod q\), replacing \(p^{-s}\) by \(\chi(p)p^{-s}\) makes the fixed-level section \(L(3^j s,\chi^{3^j})/L(3^{j+1}s,\chi^{3^{j+1}})\), with all characters taken modulo the same \(q\). On the \(3\)-primary part of the character clock the power map removes one digit of the order each time; on the prime-to-three part it is invertible.

The signs of the cubic modes can also be kept instead of evaluated away:
\[
 \log(1+x^m+x^{2m})=\sum_{k\ge1}\frac{1-3[3\mid k]}k x^{mk}.
\]
At exponent \(e=3^v u\), \(3\nmid u\), the numerator of the total coefficient \(1/e\) is \(3^v-2\sum_{j<v}3^j=1\). The apparent negative triple-frequency terms are the exact contributions needed to avoid recounting a prime power at every scale. Each finite local factor has no zero for \(\Re s>0\), but this does not prove nonvanishing of the analytically continued zeta or \(L\)-function in that region. The infinite prime product has a convergence domain, and the meromorphic level quotients have cancelling zeros and poles. No independent RH claim follows.

## 2. An odd Fibonacci tower, but no further three-sheet Fibonacci cutoff

The prior ordinary Zeckendorf cutoff at length \(F_a\) reads the unmarked interval of exponents \(0,\ldots,F_a-1\), even though its marked prefix continuation is a Beatty set with a blocking bit. These cutoff intervals can nevertheless be nested into *actual* odd-cycle covers along indices \(a=2,4,8,16,\ldots\):
\[
 F_{2a}=F_a L_a,\qquad
 F_2,F_4,F_8,F_{16},\ldots=1,3,21,987,\ldots .
\]
Here \(F_a\) is odd when \(3\nmid a\); doubling the index preserves this property and the quotient \(L_a\) is odd. Deck-sector determinants now give the mixed-radix factors
\[
 \frac{1-x^{F_{2a}}}{1-x^{F_a}}
   =\sum_{t=0}^{L_a-1}x^{t F_a},
\]
with first arities \(3,7,47,\ldots\). Grouping prime Euler factors along this ladder gives the same unmarked Euler product as the ternary ladder. An independent mixed-radix digit here means a residue/quotient by \(F_a\), not a fixed lower Zeckendorf word. For instance \(5=F_5\) has no active digits below \(F_4=3\), but \(5\bmod3=2\). This is a precise instance of the prior failure of early unmarking.

There is no further genuine three-sheet cover between positive Fibonacci cutoff lengths once \(F_a>1\): for \(a\ge3\),
\[
 F_{a+2}<3F_a<F_{a+3},
\]
since \(F_a<F_{a+1}<2F_a\). Multiplying the index by three also necessarily makes \(F_{3a}\) even. Thus 7 is literally a *sheet degree* from length 3 to length 21, not a first missing cutoff, and the agreement with the Chan–Pak pair does not classify any Hamiltonian count. As a comparison with the old golden quintic, index multiplication by five preserves oddness and has exact degree \(F_{5a}/F_a=L_a^4-3(-1)^a L_a^2+1\), not a constant five-fold lift.

## 3. Collatz: erase a digit after changing coordinates

For the prescribed shortcut odd branch \(O_\epsilon(x)=(3x+\epsilon)/2\), \(\epsilon=\pm1\), work on \(\mathbb Z_3\) and put \(y=x+\epsilon\) so that the fixed point is at zero. Then the branch is \(y\mapsto3y/2\). The explicit change of coordinates
\[
 h(0)=0,\qquad h(y)=2^{v_3(y)}y\quad(y\ne0)
\]
is a bijective isometry and gives \(h(3y/2)=3h(y)\). On each valuation stratum it multiplies by a fixed unit; for points in different strata their distance is set by the smaller valuation, unchanged. The inverse multiplies by the reciprocal unit on the same stratum. Thus this descends to every finite 3-power clock where the marked branch is exactly the radix shift, with three inverse residues at each point of the image. In the infinite ring it is injective onto the multiples of three. It is **not** an additive coordinate change, does not normalize the even step, and does not model the integer parity decision. This is a literal dictionary for one branch, not an assertion about Collatz convergence.

## 4. Berggren: choose lifts without erasure

For Euclid slope \(x=u/v\), take two of the [Berggren generators](https://www.ejpam.com/ejpam/article/view/5323), \(C:x\mapsto x+2\) and \(A:x\mapsto 2-1/x\). Both are invertible over \(\mathbb Z/3^k\) in homogeneous coordinates. In the finite chart, the three positive-word returns \(C^{i3^k}\) for \(i=0,1,2\) fix the address mod \(3^k\) and reach each lift mod \(3^{k+1}\) because they translate by \(2i3^k\). In the infinity chart \((1:y)\), \(3\mid y\), first use \(A\) to make the denominator a unit and apply the same three translates. Return with the **positive** word \(A^{3^{k+1}-1}\): the matrix \(A=\begin{pmatrix}2&-1\\1&0\end{pmatrix}\) satisfies \((A-I)^2=0\), hence \(A^{3^{k+1}}=I\bmod3^{k+1}\). These words give all three lifts at every precision, starting from the actual positive parameter pair. The Berggren tree's three one-step children are not themselves this lift; this is a separate marked return operation on its slope addresses.

The ordinary Zeckendorf constraint is another separate type: two-bit blocks would give the three candidates \(00,01,10\), but \(01|10\) is illegal. Using \(000,010,100\) instead gives a literal boundary-zero return alphabet, so strings of \(k\) such blocks have independent ternary choices with the boundary state matched. This is a subfamily of the additive codes, not all of them, and not an isomorphism between their successor laws. The previously proved tournament-ribbon map also has all ternary words after restoring one binary colour per occupied run, but its unmarked Hamiltonian count is only \(3^k\); the numerical spectrum is not filled by that coding.

## 5. Square sums: the two Euler layers and the four detached cycles

On the reflection model for \((8,15,17)\), the product of the two reflections is the rotation by \(64\) on \(m=225\). Its degree-two odd-cycle carrier is indeed \(C_{225}\). Formally carrying the *unit* step to \(3m\) and \(9m\) gives the two successive Euler-factor cover determinants. Physically scaling both legs by three instead sends the step to \(9\cdot64\) on \(9m\). This rotation has nine orbits and determinant \((1-x^m)^9\), not \(1-x^{9m}\). The square-sum sign fold pairs those residue classes into one path and four even cycles, the five pieces of the earlier splice.

There is a second, explicitly different, determinant ledger that reads the *graph pieces* rather than the double-reflection permutation. Add a marked sentinel to close the path and orient its cycle and each of the four cold cycles. Their determinant is \((1-x^m)(1-x^{2m})^4\). After the physical six-edge splice on 2,024 labels, close the resulting path with the same sentinel, obtaining a single \(9m\)-cycle. The quotient of these two readings is
\[
 \frac{1-x^{9m}}{(1-x^m)(1-x^{2m})^4}
 =\frac{(1+x^m+x^{2m})(1+x^{3m}+x^{6m})}{(1-x^{2m})^4}.
\]
Thus the two ternary Euler factors account for the desired increase in cycle length; the denominator remembers the four detached cycles the arithmetic factors alone did not join. The sentinel edges are formal closures and need not be square-sum edges. The six interior splices really were physical. This separates a degree-two cover, a folding into five pieces, and the marked recoupling. It does not turn the five pieces into a degree-three Moore graph or establish a tournament spectrum cutoff.

Run [the executable checks](replay.js).
