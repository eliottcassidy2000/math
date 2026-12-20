# The two 13s, a quadratic read and an exact degree-29 witness

**PROVED.** An odd cycle for the [marked carry equation](fermat-marked-cycles.md) can be sought using only a quadratic read on the reciprocal trace pair. No discrete choice of a field generator is needed for its update or its value. An odd cycle there gives an explicit Boolean invariant of the physical carry rule. Every such orbit construction has degree at most \(k-2\) on the original input bits.

**FINITE-EXACT.** At \(F_5\) there are **13** cycles of the tripling map modulo rotation, two meeting the paired mark **13** times each. Exactly four cycles have odd sum of the quadratic read on the dual side. The minimum degree of a binary invariant pairing oddly with the mark is **29**, and all 4,096 such functions split equally between degrees 29 and 30. The five-coefficient formula below can be [shortened to two coefficients](fermat-affine-mark-face.md).

## Replace the mark by a step difference and then transform

Use \(k=2^n, m=k/2, Q=2^m, q=Q^2, P=q+1\) with \(n\ge3\). On nonzero exponents modulo \(P\) identify the orbits under \(H=\langle2\rangle\). Let \(T,D\) multiply the exponent by \(3,1+Q\), respectively. Put \(b=[w=2]\) for minimum signed weight \(w\), and \(e=b+b\circ D\). All sums on functions use characteristic two. Write \(I_a\) for the indicator of the single class \([a]\). Replace \(b\) by
\[
                    b'=b+I_1+I_3 .
\]
This moves the mark at \([3]\) one step back to \([1]\), leaving all cycle sums unchanged, including after applying \(D\). Thus \(e'=b'+b'\circ D\) pairs just like \(e\) with every invariant.

Fix a primitive \(P\)-th root \(\zeta\) over the binary field. Extend any binary class function \(f\) by zero at zero and put
\[
            Mf(a)=\sum_{r\bmod P}f(r)\zeta^{ar}.
\]
The result is binary by squaring and vanishes at zero since all classes have even size \(2k\). On classes its matrix has entries \(\sum_{h\in H}\zeta^{arh}\), so it is symmetric for the ordinary inner product **on classes**. It squares to the identity by Fourier inversion, since negation is in \(H\) and \(P\) is odd. It interchanges the actions of \(T\) and \(T^{-1}\) on functions and commutes with \(D\).

Write \(\operatorname{St}_s(z)=\sum_{0\le i<j<s}z^{2^i+2^j}\) for the absolute subtrace of an element of \(\mathbb F_{2^s}\), and let \(\operatorname{Tr}_s\) be its absolute trace. For \(z=\zeta^a\) one has
\[
                     Mb'(a)=\operatorname{St}_{2k}(z).
\]
Indeed the pairs of exponents in the sum can be grouped by cyclic distance. Distance \(k\) contributes \(k\) ones and cancels. Each distance \(1\le j<k\) contributes the column for \([1+2^j]\). Distances 2 through \(k-2\) are exactly the weight-two columns by the [mark count](fermat-marked-cycles.md#states-one-step-and-the-two-sets-of-marks). The two remaining distances contribute \([3]\) and \([1]\), since \(2(1+2^{k-1})=1\bmod P\).

## The quadratic read

For \(a\ne0\) set
\[
   t=z+z^{-1},\qquad S=t+t^Q,\quad V=t^{Q+1},\quad
   J(c)=\operatorname{St}_m(c)+\operatorname{Tr}_m(c).
\]
Then
\[
          \boxed{\quad Me'(a)=J(S)+J(V).\quad}                    \tag{1}
\]
Pairing each conjugate of \(z\) with its inverse gives \(\operatorname{St}_{2k}(z)=\operatorname{St}_k(t)+k\). Pairing the conjugates of \(t\) over the half field gives \(\operatorname{St}_k(t)=\operatorname{St}_m(S)+\operatorname{Tr}_m(V)\). The [twisted swap](fermat-trace-pair.md#split-the-power-of-two-into-two-ordered-coordinates) on reciprocal coordinates sends \((S,V)\) to \((V,S^2)\), proving (1).

The domain consists of the nonzero pairs in \(\mathbb F_Q^2\) with
\[
               \operatorname{Tr}_m(S/V)=\operatorname{Tr}_m(V/S^2)=1
\]
modulo simultaneous squaring. Indeed \(S/V,V/S^2\) are precisely the two trace-one coordinates of the [field model](fermat-trace-pair.md). The [polynomial update](fermat-trace-polynomial.md#reciprocal-trace-and-norm) is
\[
                   (S,V)\mapsto\big(S(S^2+V+1),V(V+S+1)^2\big).
\]
The quadratic read is invariant under simultaneous squaring. An orbit sum uses each simultaneous-squaring class once per visit, stopping at the first return **modulo** simultaneous squaring.

For a cycle \(O\) of this permutation let \(\widetilde O\) denote all its original exponents, including every rotation. The physical invariant
\[
          Y_O(r)=M1_O(r)=\sum_{a\in\widetilde O}\zeta^{ar}
\]
satisfies
\[
             \langle Y_O,e\rangle=\sum_{(S,V)\in O}(J(S)+J(V)).
\]
This follows by moving \(M\) across the inner product with \(e'\). The invariants \(Y_O\) form a basis of all rotation- and tripling-invariant functions because \(M\) preserves the invariant space and is invertible. Thus **some odd cycle for (1) is equivalent to the desired deficiency**, just as for the physical mark. It is not necessary to match the two cycles point for point.

The [degree-preserving transform](fermat-carry-fourier-degree.md) explains which affine coordinate preserves the spatial Boolean degree. The quadratic formula in the pair uses reciprocal coordinates.

## High-degree coefficients of the invariant

Take the unique multilinear expansion on the \(k\) ordinary input bits of \(r-1\). For a function \(Y\) let \(C_I(Y)\) be the coefficient on the monomial using all sites **except** the subset \(I\) of positions, counted from bit zero. For \(Y_O\),
\[
 C_\varnothing=C_{\{i\}}=0,\qquad
 C_{\{i,j\}}=(|O|\bmod2)[i-j\text{ odd}].                       \tag{2}
\]
Here \(|O|\) counts rotation classes. In the expansion of \(z^r\) the coefficient is
\[
 z(1+z)^{q-1-\sum_{i\in I}2^i}
                  =(1+z)^{-\sum_{i\in I}2^i}
\]
since \(z^q=z^{-1}\). Sum first over one rotation class. For \(h=1/(1+z)\), replacing \(z\) by its inverse replaces \(h\) by \(h+1\). This gives the two vanishing cases by pairing. With two omitted positions the pair contributes \(1+h^{2^i}+h^{2^j}\). Sum over \(k\) doublings. The constant cancels, and \(A=\sum_{s=0}^{k-1}h^{2^s}\) satisfies \(A^2+A=1\). Thus \(A^{2^i}+A^{2^j}\) is exactly the indicated bit. This proves (2), including the universal upper bound on degree.

## A uniform degree bound attained at the two 13s

**PROVED.** Every composite \(F_n\) here has a successful dual orbit with degree at most \(k-3\). This sharpens the general \(k-2\) bound for at least one witness. It does not require squarefreeness of the Fermat number.

Color each prime \(p\mid P\) by \(v_2(\operatorname{ord}_p 3)\). At a composite at least two colors occur. Indeed the order of 3 is even at some prime since \(P\equiv5\bmod12\), so 3 has negative Jacobi sign. If all colors were equal and positive, the halfway power of 3 modulo the product of the distinct primes would be \(-1\) at each of them. This would lift to \(-1\bmod P\) by taking an odd power, since the reduction kernels at prime powers have odd order. That contradicts [the composite sign obstruction](fermat-early-pepin.md#5-all-orbit-intersections-including-the-collatz-branch).

For **every squarefree divisor** \(d\mid P\) containing at least two colors, there are two distinct odd dual cycles interchanged by \(D\), each consisting of exponents of additive order \(d\). In particular one can take just two differently colored primes or take the entire radical. Each cycle gives a physical invariant of degree at most \(k-3\).

To prove this, first work only on units modulo \(d\), quotienting by \(H\) there. Its order is still \(2k\). A common power giving \(-1\) at two primes would require both colors to be positive and equal to one plus the two-adic valuation of the power's exponent. Thus \(\langle3\rangle\) misses \(-1\) and intersects \(\langle1+Q\rangle\) trivially, the latter being cyclic of order \(4k\). All unit cycles modulo rotation have the even length \(\operatorname{ord}_d 3\), and \(D\) pairs distinct cycles.

Project the physical \(b\) onto these quotient classes by summing over fibers modulo two. Its total parity is still odd because all marks are units. Even if different marks project to the same position, the projected \(e\) therefore has odd pairing with some invariant, by the disjoint cycle pairs.

The Fourier matrix restricted to unit rows and unit columns modulo \(d\) is invertible. Indeed by the Chinese remainder theorem it is a tensor product of unit blocks for the individual primes, with primitive roots adjusted by units. For an odd prime \(p\) the matrix \((\xi^{ab})_{a,b\ne0}\) times \((\xi^{-ab})_{a,b\ne0}\) equals the identity plus the all-ones matrix in characteristic two. The all-ones matrix squares to zero since \(p-1\) is even. The unit transform preserves the binary subspace invariant under doubling and tripling, since doubling fixes the transformed values under squaring and tripling acts by inverse substitution. It is consequently invertible on this subspace. Its images of cycle indicators form a basis, so at least one pairs oddly with the projected mark.

With \(\xi=\zeta^{P/d}\), that unit Fourier cycle is realized upstairs by the exponents \((P/d)a\) for the unit cycle modulo \(d\). On physical units the resulting \(Y_O\) has exactly the required values. The other member of its \(D\) pair also works because \(e\) is \(D\)-invariant. Both have degree at most \(k-3\) by (2) and the even cycle length. Distinct such cycles give independent invariants by the invertibility of \(M\). The argument guarantees a witness on each mixed denominator **assuming compositeness**. It does not supply two differently colored primes at a new rung.

## Thirteen cycles at the first composite

Put \(p=641,\ \ell=6{,}700{,}417\), so \(P=p\ell\) at \(n=5\). Define \(\chi(a)\) on nonzero residues modulo \(\ell\) by comparing
\[
                    a^{(\ell-1)/6}=5^{\chi(a)(\ell-1)/6}\pmod\ell ,
                    \qquad \chi(a)\in\mathbb Z/6 .
\]
The [checker](../04-computation/experiments/fermat_marked_subtrace.py) certifies the primes, that 5 is primitive, and
\[
 \chi(2)=\chi(3)=\chi(p)=0,\quad \chi(1+Q)=3,\qquad
 \operatorname{ord}_{p}(3)=640,\quad \operatorname{ord}_{\ell}(3)=558368 .
\]
The six unit cycles \(U_i\) have \(\chi(r)=i\). The six cycles \(V_i\) on nonzero multiples of \(p\) have the same labels. There is one cycle \(W\) on nonzero multiples of \(\ell\). To see exhaustiveness, modulo \(\ell\) the group generated by 2 and 3 has order \(\operatorname{lcm}(64,558368)=(\ell-1)/6\), and modulo \(p\) it is the entire unit group. On the product the order of 3 is \(11{,}167{,}360\), and its halfway power differs from \(-1\). Thus \(\langle3\rangle\cap H=\{1\}\), giving the full \((p-1)(\ell-1)/6\) residues per unit cycle before quotienting. The respective cycle lengths on classes are \(11{,}167{,}360,17{,}449,10\).

The 29 labels \(1+2^j\), \(2\le j\le30\), distribute among \(U_0,\dots,U_5\) with counts
\[
               (7,5,2,6,3,6).
\]
Adding the shift by three gives \((13,8,8,13,8,8)\). Thus the odd count comes from the two opposite residue classes with the same cubic label.

### Where the odd cycles go under the transform

Let \(\eta=\zeta^p\) and \(g_i=\sum_{\chi(a)=i}\eta^a\), summing over nonzero residues modulo \(\ell\). These bits are binary since \(\chi(2)=0\). On a unit input \(r\) both \(Y_{U_i}\) and \(Y_{V_i}\) equal \(g_{i+\chi(r)}\). For \(V_i\) substitute \(a=pv\). For \(U_i\) write \(a=pv+\ell u\) and sum over all nonzero \(u\bmod p\), which contributes one. Also \(Y_W=1\) there. Hence the odd-sum test for either of the first two families reads \(g_i+g_{i+3}\).

Exactly **one** of the three bits \(g_i+g_{i+3}\) for \(i=0,1,2\) is one. They are the three period sums for the index-three subgroup modulo \(\ell\). Fourier inversion on the three nonzero cosets gives the matrix with entries \(g_{i+j}+g_{i+j+3}\) indexed modulo three, squaring to the identity. Indeed the subgroup has even size, is closed under negation and contains two, so the preceding quotient argument applies. A binary row has odd weight and cannot consist entirely of ones in this invertible matrix. Thus exactly one opposite pair each of \(U_i,V_i\) carries odd dual sums. Which pair depends on the choice of primitive root. The cycle \(W\) gives zero. The odd \(V\) cycles give degree 30 by (2), and the odd \(U\) cycles give degree at most 29.

## A five-coefficient certificate

**FINITE-EXACT.** For every invariant \(Y\) at \(F_5\) the following identity holds on the original 32 bits.
\[
     \boxed{\ \langle Y,e\rangle=
       \bigoplus_{j\in\{2,5,8,11,13\}} C_{\{0,1,j\}}(Y).\ }       \tag{3}
\]
Use the **physical** cycle indicator basis in order \(U_0,\ldots,U_5,V_0,\ldots,V_5,W\), with the first coordinate the least significant bit. The five coefficient rows are the masks
\[
            \mathtt{780},\ \mathtt{a00},\ \mathtt{e76},\ \mathtt{506},\ \mathtt{6f9}
\]
in hexadecimal. Their XOR is \(\mathtt{009}\), the two 13s. Thus every successful invariant has degree at least 29. Moreover \(C_{\{0,1\}}\) has mask \(\mathtt{fc0}\), independent of the marked functional. By (2) and the dual basis property, this bit decides the presence of **any** degree-30 term. Consequently half the \(2^{12}\) successful functions have degree 29 and the other half degree 30. In particular each of the physical indicators of the two cycles with 13 marks attains the minimum.

To reproduce the certificate, use that a coefficient omitting \(I\) is the XOR over inputs \(x=r-1\) zero at all sites in \(I\). All required sites are below 14. In each sextic class form a parity histogram \(H_i\) of the labels \(1\le v<\ell\) by their low 14 bits. For fixed low residue \(y\) of \(r\) the parity for \(U_i\cup V_i\) is
\[
              \sum_{a=0}^{p-1} H_i(y-\ell a),
\]
since the lifts are \(v+\ell a\). For \(V_i\) it is \(H_i(\ell y)\) because \(p^{-1}=\ell\bmod 2^{14}\) and \(\chi(p)=0\). Subtract by XOR and count \(W\) directly. The [checker](../04-computation/experiments/fermat_marked_subtrace.py) rolls the first sum over \(y=\ell t\) and obtains all the displayed masks.

Run `python3 -B 04-computation/experiments/fermat_marked_subtrace.py`. It also checks (1) directly at every opposite pair for \(n=3,4\) using the [small field enumerator](../04-computation/experiments/fermat_trace_pair.py).

### Degree 28 is possible only away from the marked test

**FINITE-EXACT.** The entire 13-dimensional invariant space at \(F_5\) has the following distribution.

| Boolean degree in the 32 input bits | All functions | Pairing oddly with the mark |
|---|---:|---:|
| Constant, including zero | 2 | 0 |
| 28 | 2 | 0 |
| 29 | 4,092 | 2,048 |
| 30 | 4,096 | 2,048 |

For this lower bound the histogram needs 15 bits. The checker uses 16 bits to cover the shorter pairing formula as well. The common kernel of \(C_{\{0,1\}}\) and \(C_{\{0,1,j\}}\) for
\[
                   j=2,3,5,7,8,9,10,11,13,14
\]
consists exactly of the four masks \(\mathtt{000},\mathtt{03f},\mathtt{1fc0},\mathtt{1fff}\), as the checker verifies. These are the constants and the unit and nonunit indicators. For the two nonconstant possibilities it suffices to test the nonunit indicator.

Its degree is already at most 29 by (2) and the two-hole mask. Therefore its degree-29 coefficients are unchanged by cyclic rotation of the omitted sites. Indeed doubling rotates the input bits with one complemented site, and an affine translation does not affect the top homogeneous terms. Any three sites fit after rotation in \(0,\ldots,21\), starting at zero, by cutting at a largest cyclic gap of size at least 11. The checker verifies zero on all these triples and one at the four omitted sites \(0,1,7,14\), proving degree exactly 28. For these checks it counts the nonzero multiples of \(p\) and \(\ell\) modulo \(2^{22}\). Any complete block of \(2^{22}\) consecutive multipliers contributes an even number of entries zero at the specified positions, so only the last partial block of each progression is needed. This separates the cost of being nonconstant from the cost of seeing the mark by exactly one degree at this width.

**OPEN.** The masks in (3) exploit the actual index-six classes of \(F_5\). The general criterion (1) neither assumes such classes nor proves an odd orbit for every \(n\ge33\). In particular the upper bound on witness degree does not establish its existence.
