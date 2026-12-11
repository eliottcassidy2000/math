# Exact minimum numbers of marked Heisenberg subgroup charts

**Proved.** In \(G=\mathrm{UT}_3(\mathbb F_p)\) for any odd prime \(p\), a subgroup chart consists of the cosets of one cyclic order-\(p\) subgroup with all marked moments \(0,\ldots,r\) on each, \(0\le r\le p-1\). The exact minimum number of subgroup charts needed to recover everything the **full** order-\(r\) bank sees is
\[
                        \begin{cases}
                              2p-1 & r=0,\\
                              p-r & 1\le r\le p-1 .
                        \end{cases}
\]
For \(p=3\) the numbers are \(5,2,1\), not the \(6,3,1\) for fixed parallel affine directions. In the unweighted case this extends the [five-chart finite Heisenberg result](slack_seminar_heisenberg_cyclic_transfers_affine_line_code_20261211.md) to all odd primes. These are ordinary finite-chart observations, not an analytic assertion about Kummer realization.

## 1. The minimal generating space is an invariant quotient

Use symmetric coordinates and the product
\[
 (x,y,s)(a,b,c)=(x+a,y+b,s+c+(xb-ya)/2).
\]
Then every coset of a cyclic subgroup is an affine line, and across all subgroups and all cosets the bank includes every affine line with linear parameter. Using the unweighted line-indicator span from the cited result, marked moments through \(r\) enlarge the row span to reduced polynomials of degree at most \(2(p-1)+r\): multiplying a line indicator by a polynomial of degree at most \(r\) gives a linear combination of its first \(r+1\) moments, and one can split every target monomial at these degree bounds. By the standard complementary monomial pairing, the blind space \(W\) is reduced polynomials of total degree at most \(p-2-r\). This also follows by the degree of a restriction to a line and dual dimensions. Put \(k=p-1-r\); thus \(W=P_{k-1}\), with \(P_{-1}=0\).

Identify row vectors with \(R=\mathbb F_p[G]\), and write \(I=W^\perp\) for the full row space. One subgroup chart generates a **cyclic left ideal**: its highest moment on the origin subgroup generates its smaller moments and every coset translate. To check the generator statement, write \(X=g-1\), where \(g\) generates the subgroup. The coefficient of \(X^\ell\) in \(\sum_{t\in\mathbb F_p}t^j g^t\) is \(\sum_t t^j\binom t\ell\). It vanishes below \(\ell=p-1-j\) and equals \(-1/\ell!\) at that degree. Thus the \(r\)th moment generates \(X^{p-1-r}\mathbb F_p[H]\), which contains the lower moments.

The augmentation ideal \(\mathfrak m\) is the Jacobson radical of the group algebra of a finite \(p\)-group. By Nakayama, the fewest origin moment vectors from the chart bank that generate \(I\) is exactly \(\dim I/\mathfrak m I\): fewer cannot span this quotient, and a basis can be chosen from the supplied vectors. Dually, \((I/\mathfrak m I)^*\) is \((P/W)^G\), where \(P\) is the full function space. This is the space of profiles whose every translation difference lies in \(W\), taken modulo \(W\).

## 2. Solve the invariant quotient, retaining the shear

For \(k=0\), the quotient invariants are simply the constants. Otherwise the central translation \(s\mapsto s+1\) shows that every \(s\)-dependent monomial of an invariant representative must have total degree at most \(k\): the top such terms differentiate in \(s\) without cancellation, since all reduced \(s\) exponents are below \(p\). The horizontal part can have degree at most \(k+1\), since a higher top term would have a nonzero horizontal derivative of degree above \(k\), which cannot be canceled by shearing the \(s\)-dependent terms of degree at most \(k\).

Write \(Q(x,y)\) for the degree \(k+1\) part. In degree \(k\), a horizontal generator replaces \(s\) by \(s+y/2\) or \(s-x/2\), up to the lower-degree effect of shifting \(x\) or \(y\). Its degree-\(k\) change must be purely horizontal to cancel the derivative of \(Q\). A nonconstant shift of a polynomial in \(s\), of \(s\)-degree between two and \(p-1\), has positive \(s\)-degree. (Work over \(\mathbb F_p(x,y)\); since \(k<p\), the degree-\(k\) comparison is unaffected by reductions.) Thus the degree-\(k\) part is \(H(x,y)+sR_0(x,y)\), with \(R_0\) homogeneous of degree \(k-1\). The exact compatibility equations are
\[
                 Q_x=-yR_0/2,\qquad Q_y=xR_0/2 .
\]
Mixed partials and Euler's homogeneous identity give \((k+1)R_0=0\). If \(k<p-1\), this forces \(R_0=0\) and then \(Q=0\), so the quotient consists of the \(k+1\) horizontal forms of degree \(k\).

If \(k=p-1\), every \(R_0\) is allowed. For \(R_0=x^i y^{p-2-i}\) take \(Q=-x^{i+1}y^{p-1-i}/(2(i+1))\); its exponents are below \(p\) and direct differentiation gives the equations. This \(Q\) is unique among reduced homogeneous horizontal forms of degree \(p\), because a reduced polynomial with both derivatives zero is constant. Thus the quotient has \(p\) independent coordinates from \(H\) and \(p-1\) from \(R_0\). No nonlinear or alternate subgroup chart is needed for these linear ranks.

## 3. Explicit optimal banks

For \(r=0\), the origin sum at \((a,b,c)\) on the invariant quotient is \(-H(a,b)-cR_0(a,b)\): the degree-\(p\) term \(Q\) sums to zero along the line. Use the \(p\) subgroups generated by \((1,b,0)\) for all \(b\in\mathbb F_p\), and the \(p-1\) generated by \((1,b,1)\) for \(b=0,\ldots,p-2\). Interpolating in \(b\) first recovers \(H\) and then \(R_0\). For \(r\ge1\), the highest moment reads \(-H(a,b)\), so just use \((1,b,0)\) for \(b=0,\ldots,k\). In both cases these evaluations span the dual of the necessary generating space, hence the indicated charts recover the full bank. The [exact small-prime replay](../../04-computation/experiments/heisenberg_minimum_marked_charts_20261211.js) checks the full rank and the augmentation-quotient dimension separately.

The gain over parallel directions comes from the interaction of \(s\)-shear with horizontal differentiation. Discarding the shear would replace this invariant quotient by the larger space of ordinary homogeneous forms in all three coordinates.
