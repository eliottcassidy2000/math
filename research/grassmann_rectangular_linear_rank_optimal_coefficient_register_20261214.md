# Optimal coefficient fields for the rectangular Grassmann fixed-point rank read

Take V=A⊕B⊕C over F_q, q=p^f, with respective dimensions a,b,s, a,b>0. The additive bank E=Hom(B,A) acts through (1+u) on V, fixing the other blocks. Let D=Σ_g α_g(U_g−I), summing over an F_p-basis of E, with coefficients in K=F_(p^m). For a given Grassmann chart Gr(k,V), 1≤k<dim V, the task is to obtain the **exact rank formula**
$$
 \operatorname{rank}_K D=\frac{p-1}{p}\left(|\mathrm{Gr}(k,V)|-|\mathrm{Gr}(k,V)^E|\right).
$$
The universal independent-coefficient construction uses degree fab. The optimal degree on these charts can be much smaller. The theorem below is for this particular rank read, not for all possible statistics of a linear operator.

## Stabilizers and the exact register problem

A k-plane W supplies J=W∩A and P=projection of W to B. Its stabilizer consists of u with u(P)⊆J. The possible dimension pairs i=dim J,j=dim P are exactly i+j≤k≤i+j+s (with i≤a,j≤b). For the forward implication, the remaining dimensions project injectively to C after removing J; for the reverse, choose W=J⊕P⊕T with T in C. The orbit is nonfixed precisely when i<a and j>0.

Expand all coefficients in an F_p-basis of K. The resulting first-order coefficient consists of m arbitrary rational slices C_1,...,C_m in Hom_Fq(B,A), not m chosen group elements whose returns are subsequently multiplied. On the regular orbit algebra K[E/H], the class of D modulo the squared augmentation ideal is zero exactly if **all** slices belong to H. With a nonzero class, D is one variable after a change of generators and has only size-p blocks. With zero class, its map from K[t]/(t^p) is not flat, by [Carlson's elementary abelian rank-variety criterion](https://sites.math.washington.edu/~pischool/Notes/Carlson.pdf#page=7), so that nonfixed orbit cannot have all size-p blocks. Since every orbit rank is at most its size times (p−1)/p, rank deficits do not cancel. This complements the [generic joint-rank theorem](https://github.com/eliottcassidy2000/math/blob/e105a72026935b91979e743eb8f8124dd71ae410/research/fermat_linear_modular_read_recovers_all_synchronous_fixed_frames_20261214.md).

For k<a, using j=1, i=k−1 shows that the exact condition is dim_Fq span{C_l v}≥k for every nonzero v∈B. It is also sufficient: every nonfixed P contains a nonzero v, while its allowable i is at most k−1. For a≤k≤a+s the same argument with j=1, i=a−1 makes that lower bound a. For k>a+s transpose the rectangular bank and pass to the annihilator W^⊥; use parameters (b,a,d−k), where d=a+b+s. This converts the high chart to the low case.

Consequently take (a',b',h)=(a,b,min(k,a)) for k≤a+s, and (b,a,d−k) for k>a+s. The **optimal coefficient degree m** is the least integer m≥h such that
$$
 b'\ \le\ \max(a',m)\bigl(\min(a',m)-h+1\bigr).
$$

## Proof of the optimum via a matrix code

The linear map v↦[C_1v ⋯ C_mv] embeds the b'-dimensional source as an F_q-linear matrix space in a'×m with every nonzero matrix of rank at least h. Dropping h−1 rows or columns is injective on this code (otherwise a nonzero difference would have rank at most h−1). Drop rows or columns so that h−1 hits the smaller dimension, giving the bound.

For the converse suppose a'≥m, and take m independent points in L=F_(q^a'). Evaluate all q-linear polynomials
$$
 f(z)=\sum_{i=0}^{m-h}f_i z^{q^i}, \qquad f_i\in L.
$$
On the span of the evaluation points the kernel has dimension at most m−h for every nonzero polynomial, by the ordinary polynomial root bound. Thus the evaluation matrices have rank at least h and form a code of dimension a'(m−h+1). For m>a' transpose this construction. Take any b'-dimensional linear subcode. Its columns define the required C_l slices and hence the coefficient map into K. This proof works for all prime powers q, and the extension is measured over F_p, not over F_q.

## Both complementary charts with one register

A central chart (a≤k≤a+s) forces degree max(a,b). Its test says that no rational rank-one pairing ξ C_l v vanishes for *all* l. This condition also suffices for every chart on the same frame. If both charts are exterior on the same side, use the larger of their required ranks in the matrix-code formula.

The remaining case has one chart below and one above, and with k≤d/2 their exterior rank requirement is k on both sides. Assume a≤b by swapping shores. The same minimum m given by the a×m code of dimension b and distance k already works for both sides. Indeed m≤b, since m=b satisfies the inequality. In the code construction take the b-dimensional subspace to contain the entire multiplication-code component f(z)=f_0 z. This is possible: that component has dimension max(a,m)≤b. If a≥m, trace pairing with any nonzero ξ∈A^* applied to f_0 times the m independent evaluation points surjects onto F_q^m. If m>a, the transposed construction evaluates f on a independent points: for every nonzero argument in their span, multiplication by f_0 surjects onto F_(q^m). The condition in the opposite direction thus holds with rank m≥k. This proves optimality also for one joint register on complementary charts.

## Hankel reuse and the concrete four-mark example

The full Hankel subbank (constant along each anti-diagonal in a fixed rectangle chart) has exactly the same optimal central degree max(a,b). For any rational nonzero ξ∈A^*, v∈B, the functional C↦ξCv is nonzero on the Hankel bank: its coefficients are the convolution of the two nonzero coordinate polynomials. Thus all rank-one failures identified by the central-chart lower bound still matter. When q=p, the optimal coefficients are immediate: take t of field degree max(a,b) and the Hankel coefficient matrix C_ij=t^(i+j) in zero-based coordinates. The product of the two evaluation polynomials is nonzero, giving the universal central test with that degree. Over general q, use the same construction over F_(q^max(a,b)), expand its F_q slices, and place those slices in the F_p register of degree max(a,b) as above.

For the 2×3 rectangle and its four-mark Hankel clip over F_3, degree **three is necessary and sufficient** for one common operator on both the 2- and 3-plane charts. Use t^3−t−1=0. This drops the register from four independent coefficients on the clip (or six on the full bank) to three. There are 1,210 planes in each chart; fixed counts 1 and 13 give ranks **806 and 798**. The companion realization needs three base-field register coordinates, not the number of tensor marks. This is an optimal framed finite-field read, not a cross-prime absolute-shtuka construction.

## The same optimum counts mixed return terms

One can use the m slices themselves as actual mixed returns, rather than carry all fab elemental generators into the final operator. With a basis e_l of K over F_p take Σ_l e_l(U_(C_l)−I). On every orbit its first-order class is the same as that of the expanded generator formula, so it has the same exact fixed-count rank. Conversely an operator using t arbitrary mixed return terms has all its first-order slices in the F_p-span of those t returns. If it gives the exact rank, that span also avoids containment in every proper occurring stabilizer. Independently weighting a basis of that span over an extension of degree at most t would then also give the exact rank. The optimal coefficient degree above therefore equals the optimal *number of mixed terms* **for this rank identity**. This does not lower-bound the arity needed merely to distinguish a particular pair by some different statistic.

In the 2×3 Hankel clip the three mixed returns are the three F_3 components of the t^(i+j) matrix. No two mixed returns with any scalar coefficients realize the exact fixed-count rank formula on both charts, even though two mixed terms can distinguish other circuit frames by a different norm statistic.
