# Balanced stride gaps dominate every Rule 126 translation count

[Gauss's translation histogram product](https://github.com/eliottcassidy2000/math/blob/964a92a9e489f1de3ecfca75cbd8911ff5f58506/research/gauss-rule126-time-cube-translation-gap-product.md) tells how many translations preserve each common-column count for a fixed dyadic stride set. There is a universal optimizer over the stride sets: at fixed width 2^m and fixed number h of strides, the same choices maximize **each histogram coefficient simultaneously**, not just the number of valid translates.

Assume 1<=h<=ceil(m/2). Put u=1+x, v=x, and F_g=u^g-v^g. Write the stride indices j_1<...<j_h, and the effective gaps g_i=j_(i+1)-j_i-1 for i<h and g_h=m-j_h for the end. For an admissible set these are positive. By the cited product the histogram, recording a translate with 2^(m-k) common columns at degree k, is

    x^h u^max(j_1-1,0) product_i F_(g_i).

The maximizing sets start with j_1=0 and have their h effective gaps as equal as possible. They all have the same polynomial, which coefficientwise dominates any other set. They are the only global maximizers for the total number of valid translates, or for any weighted sum of the histogram using weights x^k with x>0.

**Move the start.** Shift every stride one bit to the left. This reduces j_1 by one and increases only the effective last gap by one. If j_1>=2 use F_(g+1)-u F_g=x^g. If j_1=1 the exponent of u stays zero; use F_(g+1)-F_g=xF_g+x^g. Both differences have nonnegative coefficients and are strictly positive at every x>0. Repeat until j_1=0.

**Balance the gaps.** If b>=a+2, transfer one bit from effective gap b to a. The product difference is
    F_(a+1) F_(b-1) - F_a F_b = (uv)^a (u^(b-a-1)-v^(b-a-1)).
Again every coefficient is nonnegative and its value is strictly positive for x>0. The procedure terminates, e.g. by decreasing the sum of squared gaps. Every positive gap vector of sum M=m-h+1 with j_1=0 corresponds to one stride set.

Writing d=floor(M/h) and r=M mod h, the optimal histogram is x^h F_d^(h-r) F_(d+1)^r, realized by binomial(h,r) stride sets. Its explicit dominance also optimizes the number of translates retaining *at least* any specified number of common columns. It does not assert stochastic dominance after renormalizing by the number of valid translates. The statement concerns the fixed public Rule 126 panel and does not model prime-gap contacts or the Rule 30 center.
