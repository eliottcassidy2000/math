# Exact dyadic Smith read in sufficiently deep #885 boxes

Euler's digit-power lower bound can be made an **exact valuation** in a deep one-branch box. After stripping the digit powers, the confluent matrix is integrally a Laguerre moment matrix; its Smith valuations are \(2j-s_2(j)\), not the sum of the individual row bounds. Here s_2 denotes binary digit sum.

Use the anchored curvature D and let both node axes be constant modulo 2^(t+2), with all positive roots on the same odd mod-4 branch. Let \(X=(x-x_0)/4,\ Y=(y-y_0)/4\), so the normalized nodes are all multiples of 2^t. Define
\[
 W_k=2(k-1)-s_2(k-1),\qquad e_k=\max_{1\le i\le k}(s_2(i)-1).
\]
If \(t\ge W_k+e_k+1\), then
\[
 \boxed{\ v_2(\det D)=v_2(V_xV_y)+v_2(C_k)\ },
 \qquad
 v_2(C_k)=-k(k+3)+\sum_{i=1}^k s_2(i)+s_2(k),
\]
with C_k the sharp real Gamma constant. For five-by-five k=4, it is enough to have both axes constant mod 256 and the stated root branch. The exact valuation is \(v_2(V_xV_y)-22\). In particular the necessary archimedean comparison simplifies to
\[
 \operatorname{odd}(V_xV_y) > R^{18}/175
\]
in that deep branch, even before including any odd-prime branch divisors. Here odd(·) means the positive integer left after removing all factors of two.

## Integral moment proof

In the double Newton read on X,Y, factor 2^{s_2(i)} from row i and the same from column i. Euler's binomial valuation calculation gives \(s_2(r)+s_2(s)\) for the coefficient of X^rY^s in the analytic unit-root expansion; for sufficiently deep nodes this factoring is valid term by term. The leading contribution at position i,j comes from r=i,s=j. Up to multiplication of rows and columns by units (signs, odd factorial parts and powers of the odd base value), these coefficients after normalization are exactly
\[
 (2i+2j-3)!!,\qquad i,j=1,\ldots,k.
\]
Indeed the coefficient in X^iY^j has factorial factor \(2(2(i+j-1))!/[(i+j-1)!i!j!]\), which is \(2^{i+j}(2i+2j-3)!!/(i!j!)\). The common mod-4 branch is what licenses this analytic expansion for the literal positive roots in every entry.

With indices a,b=0,...,k−1, the resulting Hankel matrix \((2(a+b)+1)!!\) is the normalized moment Gram matrix of a Gamma distribution with shape 3/2 and scale 2. Change to the monic scaled Laguerre polynomials
\[
 P_j(x)=(-2)^j j! L_j^{1/2}(x/2).
\]
Their coefficient of x^m is \((-1)^{j-m}\binom jm\prod_{\ell=m+1}^{j}(2\ell+1)\), an integer, and leading coefficient one. This is an integral unimodular basis change on both sides. Orthogonality gives diagonal norms \(2^j j!(2j+1)!!\), with valuations \(2j-s_2(j)\) in increasing order. The largest is W_k.

In the actual Newton matrix, a term with r>i contributes at least \(t(r-i)+s_2(r)-s_2(i)\ge t-e_k\) beyond its stripped row factor; the analogous statement holds for s>j. Every nonleading position therefore differs from the confluent matrix by a multiple of 2^(W_k+1). Its Smith exponents are unchanged: if M is the normalized confluent matrix and E the error, all entries of M^{-1}E lie in 2Z₂, and I+M^{-1}E is invertible over Z₂. This proves an exact Smith read of the stripped matrix as well as its determinant valuation.

Restoring the digit factors adds \(2\sum_{i=1}^k s_2(i)\), and converting the Vandermondes from X,Y to x,y subtracts \(2k(k+1)\) from the local coefficient's valuation. Combining gives the displayed formula; at k=4 the stripped Smith exponents are (0,1,3,4). The odd-part inequality uses \(C_4=175/2^{22}\) and the strict real upper bound from [the sharp curvature analysis](kaczynski_erdos885_fekete_sharp_diameter_bound_20261211.md). It is a concrete local–global exclusion, not a resolution of Erdős #885.
