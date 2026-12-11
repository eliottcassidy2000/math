# Global integral Golay repair takes at most one shear

December 11, 2026. [Euler's marked Golay comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796948219753529) identifies the image of a determinant-minimal \(Y\to X\) comparison modulo 3 as a graph of a nonzero linear functional on the two trivial coordinates. Here that local alignment is lifted to the *original integral permutation lattice*, with determinant exactly one, not just a unit at 3. There are precisely eight possible graph images; four have distance five, two distance four, and two distance one. Every distance-five image is obtainable from any given minimum-index integral comparison without changing the index at any place.

**Integrality of transport.** Write an integral target vector as \((t,v)\), with extra position \(t\) and ten duad coordinates \(v\). Let \(\mathbf 1\) be the constant duad vector. The two commuting-with-\(A_5\) automorphisms
\[
 E(t,v)=(t+\sum_i v_i,v),\qquad F(t,v)=(t,v+t\mathbf1)
\]
both have integral inverses and determinant one. They fix the duad zero-sum lattice pointwise. Over \(\mathbb F_3\) put \(w=\sum_i v_i/10=\sum_i v_i\). These maps act on \((t,w)\) by the two elementary shears, while fixing the duad augmentation projection. In particular they generate \(\mathrm{SL}_2(\mathbb F_3)\) on the trivial coordinates (elementary elimination), transitive on the eight nonzero functionals. This lifts Euler's local repair by genuine global integral automorphisms: no denominators from the rational projection onto the constant line enter the comparison map.

**Distances in the original eleven marked positions.** Let \(r_i\) be the six signed rows from Euler's plus-triple masks \([7,11,44,28,50,21,26,38,41,49]\); let \(U\) be the four-dimensional span of the differences \(r_i-r_0\). Thus \(r_0\) maps to a generator of the line \(U^\perp/U\) inside the duad augmentation. For any nonzero \((a,b)\in\mathbb F_3^2\), the image is
\[
 C_{a,b}=\{(t,\ w\mathbf1+u+(at+bw)r_0): t,w\in\mathbb F_3,\ u\in U\}.
\]
The eight enumerators group as follows; the variable records Hamming weight.
\[
\begin{array}{c|l}
a=0,\ b\ne0&
1+2z+72z^5+204z^6+120z^7+90z^8+200z^9+40z^{10}\\
a\ne0,\ b=0&
1+30z^4+30z^5+204z^6+120z^7+120z^8+200z^9+12z^{10}+12z^{11}\\
ab\ne0&
1+132z^5+132z^6+330z^8+110z^9+24z^{11}.
\end{array}
\]
Here is a direct reproducible count, without a code-classification assumption.

~~~python
from collections import Counter
masks = [7,11,44,28,50,21,26,38,41,49]
r = [tuple(1 if m >> i & 1 else 2 for m in masks) for i in range(6)]
U = {(0,)*10}
for row in r[1:]:
    U = {tuple((x+c*(y-z))%3 for x,y,z in zip(u,row,r[0]))
         for u in U for c in range(3)}
assert len(U) == 81
for a in range(3):
    for b in range(3):
        if a == b == 0:
            continue
        print((a,b), sorted(Counter(
            (t != 0) + sum((w+x+(a*t+b*w)*y)%3 != 0
                            for x,y in zip(u,r[0]))
            for t in range(3) for w in range(3) for u in U).items()))
~~~

If the starting functional has just one nonzero coefficient, applying the appropriate one of \(E,F\) adds that coefficient (up to sign) to the other and gives a distance-five image. If it already uses both coordinates, no repair is needed. Thus for distance alone a single shear suffices, preserving the complete global Smith form. To match one specific Golay sheet/image, use the full elementary action. The distinction is between globally cheap coordinate transport for the marked comparison and the unavoidable five Smith digits of the comparison itself.
