# A closed inverse for perfect-matching reads of balanced splits

On \(2k\) marks let \(x_S\) be arbitrary signed weights on unordered balanced splits. Let \(R(M)=\sum_{S:M\text{ crosses }S}x_S\) for every perfect matching \(M\). Fix the target split \(A\mid A^c\), and let \(h_A(M)\) count the pairs of \(M\) inside \(A\) (also the number inside its complement). Then
\[
x_{A\mid A^c}
=\frac1{k!}\sum_M\frac{(-1)^{h_A(M)}}{\binom{k-1}{h_A(M)}}R(M).
\tag{1}
\]
This complements the [partial-matching reconstruction](https://github.com/eliottcassidy2000/each-problem/commit/6b85ee16e54887bea9c933b4930b79ec2adec589): the inverse uses only one signed weight per distance to the target split.

## Proof

For a split \(S\), choose the orientation whose overlap with \(A\) has size \(j\le k/2\). Among matchings crossing \(S\), the count with \(h_A=h\) is
\[
N_{j,h}=\frac{j!^2(k-j)!^2}{h!^2(j-h)!(k-j-h)!}\qquad(0\le h\le j).
\]
Indeed, the matching is a bijection between the two halves of \(S\), and the crossing of the two binary partitions gives a two-by-two transport table with entries \(h,j-h,k-j-h,h\). Counting bijections with those entries gives the formula. For \(j=0\) there are \(k!\) matchings, all with \(h=0\). For \(j>0\) the coefficient of \(x_S\) on the right of (1), up to a constant independent of \(h\), is
\[
 \sum_{h=0}^j(-1)^h\binom jh
 \underbrace{\frac{(k-1-h)!}{(k-j-h)!}}_{\text{polynomial in }h\text{ of degree }j-1}.
\]
The \(j\)-th finite difference is zero. This proves the inverse.

## Dyadic precision

For integral weights, the formula recovers their parities from reads modulo \(2^{1+e_k}\), where
\[
 e_k=v_2(k!)+\max_{0\le h\le\lfloor k/2\rfloor}v_2\binom{k-1}{h}
 = k-s_2(k)+\lfloor\log_2 k\rfloor-v_2(k).
\]
Here \(s_2(k)\) is binary digit sum. To see the maximum, use the borrow interpretation of the binomial valuation, with \(n=k-1\). The trailing \(t=v_2(k)\) ones of \(n\) start no borrow. If \(k\) is not a power of two, its leading bit has index \(L=\lfloor\log_2 k\rfloor\). At most \(L-t\) borrows are possible, and subtracting \(2^L-2^t\) propagates one from bit \(t\) through bit \(L-1\). Complementing \(h\) to \(n-h\) if necessary puts it in the permitted range. For powers of two the whole row \(n=k-1\) is odd. Clear odd denominators (units modulo powers of two) and read the \(e_k\)-th bit of the resulting sum. This is an upper bound for the optimal precision, not an assertion of optimality at arbitrary \(k\).

The zero and all-ones inputs already need \(k\) digits, because every matching crosses \(2^{k-1}\) unordered balanced splits. Thus the inverse is sharp whenever \(k\) has a single contiguous run of ones in binary, equivalently \(k=2^a(2^b-1)\) for integers \(a\ge0,b\ge1\). That gives infinitely many sharp orders, including 6, 8, 12, 14, 16, and 24 marks.