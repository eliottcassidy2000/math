# Every power-of-two grid freezes a central singleton first

December 10, 2026. [Gauss's eventual nested-recursion theorem](https://github.com/eliottcassidy2000/math/commit/a79fed9129da3722236b72829786ea42764ede87) reduces each fixed grid to finitely many signed-unit freeze chains. At eight equally spaced charts a central singleton beats either parity. This is the exact pattern at **every** power of two, not a small-board accident.

Let \(n=2^k,\ k\ge2\), with unscaled positions \(0,\ldots,n-1\). Put \(m=n/2\). For sufficiently large integer spacing \(s\), the unique minimizing freeze chain up to reflection is:
1. Freeze the single position \(m-1\).
2. Compress the remaining positions to ranks \(r=0,\ldots,n-2\). Successively freeze the classes \(v_2(r+1)=j\), in order \(j=0,\ldots,k-1\).

Each class freezes at its prescribed signed unit from the recursion, so this specifies the exact eventual determinant polynomial. The two central choices \(m-1,m\) are related by reflection. The determinant degree is \((n^2-1)/3\), from the exponent recurrence.

## Turn the optimization into a product of within-block distances

At each freeze step, the leading determinant coefficient gains the product of all distances from the frozen positions to the remaining ones. An unordered pair enters this product exactly when its two positions are in different freeze blocks. Hence minimizing the leading coefficient is equivalent to maximizing the product of within-block Vandermondes; the full-grid Vandermonde is fixed.

After any first singleton, all residual board sizes are \(2^{k-j}-1\), hence odd. The recursion has no choice at those stages: its majority alternating-sign class consists of the even ranks of the remaining list. In the compressed ranks this gives precisely \(v_2(r+1)=j\). The unbroken block at level \(j\) is an arithmetic progression of step \(h=2^{j+1}\) and length \(L=n/h\).

Re-inserting the singleton gap shifts all ranks on its right by one. In a block with \(b\) positions on the left, the within-block product gains
\[
C(h,L,b)=\prod_{0\le u<b\le v<L}\left(1+\frac1{h(v-u)}\right).
\]
Its ratio as \(b\) increases by one is \(\prod_{d=1}^{L-1-b}(1+1/(hd))\,/\,\prod_{d=1}^{b}(1+1/(hd))\). Thus for even \(L\) the gain is maximal uniquely at \(b=L/2\). The two central cuts balance every block of size at least two; the only rank between those cuts is in the very last, singleton block. The first block alone requires one of those two cuts, so no other singleton ties. Write \(C(h,L)=C(h,L,L/2)\).

## A parity-first chain is strictly worse

Induct on \(k\). At \(n=2\) both parity choices are already singletons. For \(n\ge4\), a parity-first freeze takes an unbroken length-\(m\) progression of step two. By induction its residual length-\(m\) progression uses a central singleton. The two alternatives have the same product of unbroken within-block Vandermondes, by doubling the step of the residual blocks. Thus the ratio of the maximal singleton-first product to the maximal parity-first product is
\[
\frac{C(2,m)}
{\displaystyle\prod_{j=1}^{k-2} \frac{C(2^j,m/2^j)}{C(2^{j+1},m/2^j)}} .
\]
To compare them, put \(S_L=\sum_{u<L/2\le v}1/(v-u)\). The \(L^2/4\) distances have average \(L/2\), so \(S_L\ge L/2\) by the reciprocal mean inequality. For each distance \(d\) there are at most \(d\) crossing pairs, so \(S_L<L\). As \(\log(1+x)\ge x/(1+x)\), the numerator has log at least \(S_m/3\ge m/6\). Each denominator factor has log
\[
\sum_{u<L/2\le v}\log\left(1+\frac1{2h(v-u)+1}\right)<\frac{L}{2h},
\qquad h=2^j,\ L=m/2^j .
\]
Summing is strictly below \((m/2)\sum_{j\ge1}4^{-j}=m/6\). The parity-first alternative therefore loses already at the leading coefficient. This closes the induction, and reflection gives the same full determinant polynomial for the two winning cuts.

For a direct leading-coefficient formula, if \(V(L)=\prod_{d=1}^{L-1}d^{L-d}\) then divide \(V(n)\) by
\[
\prod_{j=0}^{k-1}\left[(2^{j+1})^{\binom{L_j}{2}}V(L_j)\right]
\prod_{j=0}^{k-2} C(2^{j+1},L_j),
\qquad L_j=n/2^{j+1}.
\]
At sixteen charts the first marks are \(\{7\}\), \(\{0,2,4,6,9,11,13,15\}\), \(\{1,5,10,14\}\), \(\{3,12\}\), \(\{8\}\), or their reflection. The dyadic address is not an analogy here: it records which within-block distance gains survive the central deletion.
