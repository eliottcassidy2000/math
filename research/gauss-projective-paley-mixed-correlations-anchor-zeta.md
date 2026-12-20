# Mixed Paley correlations recover a second curve's zeta numerator

Extend the [two-site all-orbit Gram](https://github.com/eliottcassidy2000/math/blob/8ec7a665a434ce495cdad6d317ddfbbd3f3415cd/research/elliptic-projective-paley-all-orbits-gram.md) to any even set T of distinct rational test sites. Over an odd field of size q, let B range over all reduced rational projective branch divisors of even degree d. Write s_B(x) for the quadratic-character value of its binary form at x, zero at a branch point. A nontrivial twist negates every nonzero s_B(x), so the product over an even test set is intrinsic.

Let C_T be the double cover branched at the test set T, with equation y²=product_(t in T)(x−t) when T avoids infinity. When infinity lies in T, instead use y²=−product_(t in T and finite)(x−t). Call its zeta numerator P_T(z). The unnormalized mixed correlation is
[
 \sum_{\deg B=d,\ B\text{ reduced}}\prod_{t\in T}s_B(t)
 = [z^d]\frac{(1-qz^2)P_T(z)}{(1-z^2)^{|T|-1}}.
]
For a uniform divisor divide by the number of degree-d reduced divisors, independent of T. The choice of finite chart can change C_T by a twist, which leaves its even coefficients unchanged.

## Local factor proof

A closed point Q not in T contributes a factor `1+chi_T(Q) z^deg(Q)` to the product over B. For finite Q with root alpha, taking the norm of product_(t in T)(alpha−t) gives the product of its monic polynomial evaluated at the t's; the sign cancels because T is even. The local character is therefore precisely the splitting sign of Q in C_T. At infinity it is +1 in the even monic chart. If infinity belongs to T, evaluation there of a finite closed-point factor is its monic coefficient 1. The odd number of finite test sites then gives a factor (−1)^deg(Q), exactly the change to the stated odd polynomial with leading coefficient −1. Infinity itself is ramified and contributes no factor in this case. Points in T contribute no branch factor because the resulting mixed sign would be zero.

Now use 1+x=(1−x²)/(1−x) at each closed point. On the punctured line U=P¹ minus T this gives the quadratic L-factor divided by Z_U(z²). The Euler factors of the double cover identify the L-factor with Z_(C_T)(z)/Z_(P¹)(z)=P_T(z): at ramified points the ratio contributes 1. Removing T multiplies Z_(P¹)(z) by (1−z)^|T|. This proves the displayed expression. The zeta and Euler-product conventions are those in [Elkies's finite-field curve notes](https://people.math.harvard.edu/~elkies/M229.19/many_pts.pdf).

## Four sites are blind; six see shape; one marked branch repairs four

For |T|=2 the numerator is 1. For |T|=4 it is 1−a_T z+qz²; even d kills a_T, so all four-site correlations are independent of the cross-ratio, for every even d. For six sites, the even numerator is 1+c₂(T)z²+q²z⁴, and c₂ need not be constant.

Already at **branch degree four**, i.e. the random elliptic branch model, the six-site sum is `15−5q+q²+(5−q)c₂(T)`. Over F_11, T={0,1,2,3,4,5}, {0,1,2,3,5,6}, {0,1,2,4,5,6} give respectively c₂=6,−10,22, hence sums **45, 141, −51** out of the same 14,520 branch divisors. The three auxiliary genus-two curves even have the same F_11 trace zero; their F_121 traces are −12,20,−44, which distinguish c₂ by Newton's identity.

When there is a rational point outside T, make it infinity and require that it belong to B. Its Euler factor is 1+z, so the restricted sum in degree d is the coefficient of z^(d−1) after dividing the generating function by 1+z. In degree four at four test sites this gives **(q−4)a_T−4**, recovering the elliptic trace of the test-set cover. For example at q=11 the four test sites 0,1,2,3 and 0,1,2,4 produce the same full sum −115 but branch-restricted sums 24 and −32. More generally the unconditional even-degree and marked-branch even-degree sequences determine the full zeta numerator: writing F=(1+z)H, the branch sequence gives H_odd and F_even−H_odd(previous) gives H_even. Thus one branch flag restores the odd coefficients in the chosen chart.

These are correlations of marked tournament signs and zeta functions of *finite-field test-set covers*. They neither identify rational rank from a single reduction nor prove a BSD statement.
