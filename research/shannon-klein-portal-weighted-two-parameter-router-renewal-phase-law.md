# Weighted arrival routers: the renewal phase boundary is exactly a spectral threshold

2026-12-22. Combine [Weil's two-parameter arrival router](https://github.com/eliottcassidy2000/math/blob/b81bb356ff8589a18ff54748c0a0fdd4490131a7/research/weil-klein-panel-two-parameter-arrival-router-optimum-and-large-clique-asymptotic.md), [our entering-line nonbacktracking renewal](https://github.com/eliottcassidy2000/math/blob/06c02db2026068778bfb7f34b3c43856b2eb5bd3/research/shannon-klein-panel-entering-line-nonbacktracking-renewal-router.md), and [Neményi's certified-rational measure](https://github.com/eliottcassidy2000/math/blob/0e0857005067e776fb1d9b4083eaec9fcca5c564/research/nemenyi-star-klein-rational-lower-weight-three-phase-optimal-walk.md).

Let alpha=portal mass/inactive mass and gamma=portal mass/exterior mass. Work throughout 0<alpha<=.01 and 0<gamma<=1, i.e. the uniform and certified-rational targets fall in the range, not the geometric target where the portal outweighs the exterior. Whole portal mass is allocated to arrival roles, B-arrival proportion f, C-arrival proportion 1-f, cross-flow t<=min(f,1-f). Allow intra-shore renewals; inactive ones average the clique, exterior ones use one-tick incidence routing with largest nonconstant renewal eigenvalue kappa: 2/7 for ordinary forgetting or 1/6 when remembering and excluding the incoming line. Other nonconstant eigenvalues have magnitude <=kappa.

**Theorem.** Put L=1-gamma/2. Then the best absolute spectral gap within this fixed incidence-uniform family has two phases:
- If L<=2kappa, no renewal is needed: f=t=1/2 achieves gap gamma/2, exactly optimal.
- If L>2kappa, optimum has no inactive renewal, t=f<1/2. Put v=1-2f. The unique crossing of
    C(lambda)=lambda³+(p+q-1)lambda²+(pq-r)lambda+p(q-r),
    Q(lambda)=lambda²-(1-q)lambda-kappa r
  is the slow root, where p=alpha(1-v)/2, q=gamma(1+v)/2, r=gamma v. The gap is one minus this root, and every other eigenmode has smaller modulus.

In particular the forgetful class changes phase at gamma=6/7, whereas the entering-line class remains strictly in the renewal phase throughout 0<gamma<=1. This gives a real effect of the extra line information, not just a small numerical improvement for one stationary measure.

## Proof of the two-parameter reduction

For fixed f,t the shore cubic is Weil's
   P(lambda)=(lambda-1)(lambda+alpha f)(lambda+gamma(1-f)) + t[(alpha+gamma)lambda+alpha gamma],
and the complementary largest renewal mode is the positive root of
   lambda²-(1-gamma(1-f))lambda-kappa gamma(1-f-t).
The coefficient change from 2/7 to 1/6 follows exactly from the entering-line incidence matrix. Both largest positive roots decrease (nonstrictly for degenerate endpoints) as t is increased: on lambda>0 the shore polynomial increases strictly and the complementary quadratic increases. For the shore the large positive root always exists: P(.4)<0 at maximal t by the estimates below, hence also for smaller t, and P is positive above its largest real root. Thus max(t)=min(f,1-f) minimizes the corresponding lower bound on absolute SLEM for each f. At f>=1/2 this bound cannot improve on L since exterior renewal vanishes at maximal t and its complementary root is 1-gamma(1-f)>=L.

For completeness, P(.4)<0 for all maximal choices: if f<=1/2 write p=alpha f,q=gamma(1-f),r=gamma(1-2f). The cubic's value is at most -.096+.08+.0008+.001+.0025<0 using alpha<=.01, gamma<=1. For f>=1/2 the same macro expression with B-renewal has quadratic coefficient <=-.49, linear coefficient <=.0025 and constant <=.0025, giving .064-.49*.16+.0025*.4+.0025<0. The largest positive shore root is at least .4; it lies below 1 for irreducible choices.

For f<=1/2 and t=f, use v=1-2f. The largest positive root lambda_s of C increases with v: for any 0<lambda<1,
   partial_v C = (gamma-alpha)lambda²/2 - (gamma+alpha gamma v/2)lambda - alpha gamma(1-v)/2 <0.
The positive incidence root lambda_i has derivative sign kappa-lambda_i/2. Evaluating Q at 2kappa gives 2kappa(2kappa-L), independent of v apart from this expression's constant normalization. Thus lambda_i decreases when L>2kappa, increases when L<2kappa, and stays constant when equal. At v=0 lambda_i=L, and the largest shore root is smaller: C(L)>0 (substitute in determinant, or divide the negative determinant at L by L-1) and C' is positive for lambda>=L. At v=1 the limiting shore root is one. This proves the claimed minimum of the maximum of the two positive roots.

## All-mode check at the selected point

At v=0 the other shore roots have opposite signs; C(-L)=2[(p+q-1)L²+p(q-r)]<0, so the negative root has magnitude <L. For a crossing when L>2kappa, lambda=lambda_s=lambda_i>.4. The same identity C(-lambda)=2[-(1-p-q)lambda²+p(q-r)] applies. If gamma<=.5, then 1-p-q>=.495, p(q-r)<=.0025 and the expression is negative. If gamma>.5, the crossing occurs before v=.5: at v=.5, lambda_i>2kappa implies 1-p-lambda_i=q-p-kappa r/lambda_i>.5gamma-p>=.2475. The determinant at lambda_i is
   (1-kappa)r lambda_i(1-p-lambda_i)-p(q-r)>0,
since lambda_i>.4, r>.25, kappa<=2/7, p<=.0025 and q-r<=.25. The bound lambda_i>.4 here follows already at the smallest allowable kappa=1/6 and gamma=1, where the root is >.43. Dividing determinant by lambda_i-1 makes C(lambda_i)<0, so the crossing has already passed. Hence at the actual crossing q<=.75 and 1-p-q>=.245, again C(-lambda)<0. The remaining positive shore root is below the largest one; the opposite-sign property follows from the positive cubic constant. 

For nonconstant renewal eigenvalues mu with |mu|<=kappa, even if negative, roots of z²-(1-q)z-r mu have modulus at most positive root of Q: taking absolute values proves |z|²<=(1-q)|z|+r kappa. Zero modes from clique/bundle averaging and portal elimination do not matter. Thus the lower bound is attained in the stated whole family, not merely a macro test.

## Certified rational target and exact witness

Neményi's masses a=2025,b=617760,c=2100 give alpha=2025/617760, gamma=2025/2100, L=29/56=0.517857142857... . For the ordinary one-bit router gamma>6/7, hence best gap gamma/2=27/56=0.482142857143... at equal cross-flow and zero renewal. For the entering-line router kappa=1/6, the new optimum is
    v=0.003920655526966729...,
    lambda=0.5171851628960324...,
    gap=0.48281483710396755... .
The original reversible certified-rational optimum was 0.195412610529...; the small spectral improvement from distinguishing entering lines occurs despite exactly the same weights and existing edges. Rational v=3920656/10^9 gives gap>0.48281483: at lambda=51718517/10^8 the exact cleared numerators of Q and C are respectively 1971086192208000000000000000000000 and 18787138176705984009288000000000000000000000000000000000. Both are positive on the increasing branches.

## Three fresh archive mechanisms
- [Principia mesoscopic cap crossover](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/research/lagrange-principia-mesoscopic-cap-crossover.md) demonstrates a new intermediate scaling when the ratio of two controls varies. Here the sign of L−2kappa rather than an assumed fixed renewal recipe controls the phase.
- [November Chan–Pak paired binary tape steering](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/05-knowledge/results/chanpak_absolute_steering_20261115/TWO_TAPE_STEERING.md) uses independent marked tapes to cancel first-order drift and certify a two-sided bracket. Here the two complementary slow roots determine the optimal physical allocation by a literal crossing.
- [Erdős square/cube growing-width crossover](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/research/erdos367-935-growing-width-square-cube-crossover-gaussian.md) distinguishes the actual tilted law from its unweighted carrier. The weighted continuation measure genuinely shifts the optimal renewal family even with unchanged graph.

The theorem is scoped to the stated parameter rectangle and this incidence-uniform one-tick family. In particular it does not cover geometric weights with gamma>1, portal idling, or unrestricted long-memory lifts.
