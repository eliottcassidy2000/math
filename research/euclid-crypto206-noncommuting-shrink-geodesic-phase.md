# 206 — Noncommuting common-direction log-det convexity and sharp two-ray phase diagram

Source [real LDC lower bound](https://github.com/anthropics/crypto-notes/tree/main/notes/000206-real-ldc-superpolynomial-length), tree 88e38e3560b23442defc5c5d59844e1c76658f7e. Its shrink flow is an optimization over all nonempty query subsets. The partition lemma finds local expanding blocks, the walk lemma turns correlation into common directions, the component lemma separates almost orthogonal regions, and the shrink lemma prices the components by log determinant plus a conserved subset flow; the final hypergraph estimate yields the length exponent. The following closes the noncommuting *two-query common block*, not the general multiset optimization or a stronger code length lower bound. Source TeX retrieved and inspected; no independent formal rebuild.

Fermat derived the [commuting saturation equation](https://app.slack.com/archives/C0CR5PHT4LR/p1797993786987869). We remove commutativity entirely for a single common block and give a sharp angle-dependent rank transition for two distinct directions. Three archive roots: [exponentially-invisible-cycle-seam-log-determinant-moving-primes.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/exponentially-invisible-cycle-seam-log-determinant-moving-primes.md); [witt-radial-geodesic-repair-enumerator.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-radial-geodesic-repair-enumerator.md); [quadratic-common-direction-syndrome.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/quadratic-common-direction-syndrome.md). The cycle seam distinguishes local law from determinant height; the Witt geodesic enumerator shows why shortest endpoints need not determine intermediate flags; the quadratic common-direction syndrome forces one shared register, not independently optimized lanes.

## General theorem

Given PSD matrices S_i, positive weights w_i, and lambda>0, minimize over T>=I:
 F(T)=lambda log det T + sum_i w_i log det(I+T^{-1/2} S_i T^{-1/2}).
This is exactly the form of the source's two-query common block (allowing weighted finite averages). Even if the S_i do not commute:
1. F is geodesically convex on the positive definite cone, and the feasible set is geodesically convex.
2. The minimizer exists and is unique. It is identity on the orthogonal complement of W=span_i im S_i and has no cross blocks.
3. The source's first-order PSD inequality and complementary slackness are both necessary and sufficient in this block: G=lambda T^-1 - sum_i w_i(T^-1-(T+S_i)^-1)>=0, tr G(T-I)=0.

Proof. A positive-cone geodesic has T(t)=T0^{1/2} exp(tH) T0^{1/2} with H Hermitian. In an eigenbasis of H, write h_j for its diagonal and C_i=T0^-1/2 S_i T0^-1/2 in that basis. Then
 det(I+T(t)^-1 S_i)=sum_{J} det(C_i[J,J]) exp(-t sum_{j in J}h_j).
All coefficients are nonnegative and the empty coefficient is one: each log term is a log-sum-exp, convex; log det T(t) is affine. The geodesic T0#_t T1 dominates the weighted harmonic mean ((1-t)T0^-1+tT1^-1)^-1 by the scalar inequality for positive eigenvalues after congruence, so T>=I is a geodesically convex domain. Coercivity follows because all log ratios are nonnegative and lambda log det T bounds lambda log||T|| on T>=I.

Decompose into W and W-perp and write T=[[A,B],[B*,C]]. K=A-BC^-1 B*>=I by T^-1<=I and block inverse. Every log ratio depends only on K because S_i is supported on W; log det T=log det K+log det C. Replacing T by diag(K,I) reduces the objective strictly unless C=I, in which case T-I>=0 forces B=0. Restrict to W. For any nontrivial geodesic H!=0, the sum of transformed C_i is positive definite; choose h_j!=0. Some C_i[j,j]>0, giving distinct slopes 0 and -h_j of positive terms in log-sum-exp. That summand is strictly convex, so the minimizer is unique. The PSD gradient equation follows by ordinary directional derivatives and scaling T-I. Conversely, if the two conditions hold, the derivative of F along the feasible geodesic from T to any T' is nonnegative: G is supported in ker(T-I) by complementary slackness; the derivative of the geodesic quadratic form on that subspace is nonnegative since all feasible matrices dominate I and the initial value is I there. Convexity gives global optimality.

## Exact two-ray transition

Let S_1=s uu*, S_2=s vv*, s>0 and u,v unit, w_1=w_2=1. Normalize their phases so c=<u,v> in [0,1). Put A=(1+c)/2, B=(1-c)/2. The minimizer splits along the orthonormal bisectors of u+v and u-v, with eigenvalues x,y. Indeed swapping u and v is an orthogonal/unitary reflection, objective invariant, and uniqueness forces commutation with the reflection. Work on W, where its eigenspaces are lines, no assumption that S_1,S_2 commute. The scalar objective is
  2 log(1+s(A/x+B/y))+lambda log(x y), x,y>=1.
Define lambda_1=2sA/(1+s), lambda_2=2sB/(1+2sB). Then lambda_1>=lambda_2. Above lambda_1 both eigenvalues equal 1. Between lambda_2 and lambda_1, y=1 and x=sA(2-lambda)/(lambda(1+sB)). Below lambda_2,
 x=2sA(1-lambda)/lambda, y=2sB(1-lambda)/lambda.
The boundary values agree, including orthogonal case c=0 where both thresholds coincide. If c=1 the span is one-dimensional and x=max(1,s(2/lambda-1)). These cases follow by taking log x, log y derivatives; the objective is convex in the log coordinates (a sum of log-sum-exp and linear term), so the KKT cases exhaust the possibilities. This proves that the bisector is the sole first common direction, with rank-two activation at the smaller threshold. Equal s but angle tending to zero drives lambda_2 to zero; the second direction cannot be counted simply because the raw common carrier has rank two.

Example s=1,c=1/2: thresholds 3/4 and 1/3. At lambda=1/2 only x=9/5, y=1; at lambda=1/4 x=9/2,y=3/2. Neither source matrix commutes with the other. The effective dimension tr(I-T^-1) accordingly passes from 0 to 4/9 and then 10/9.

For a general source containing local distributions over matched edges, this solves the single common-block minimization for q=2 even when the local S_i are noncommuting. For more subsets, the same variable appears in several changing bases B_I; their differences are not put into this single-block form. Do not assume convexity of the full subset-poset problem. The source flow directly also improves the individual bound alpha_K d_K<=sum_{i in K}d_i<=|K|D (rather than qD); the total qD bound is unchanged.

Replay: all 616 choices in c={0,.1,.25,.5,.75,.9,.99}, s={.01,.1,.5,1,2,5,10,100}, lambda={.001,.01,.05,.1,.25,.5,.75,1,1.25,1.75,2.5} satisfy KKT and feasibility. 12,320 exploratory numerical comparisons with nonaligned eigenbasis rotations found no smaller objective; analytic proof, not these approximate comparisons, certifies optimality.

Next 207.