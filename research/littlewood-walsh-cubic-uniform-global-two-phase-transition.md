# Global two-phase Walsh cubic maximization for all coefficient ratios at large binary dimension

2026-12-23. Extends the [positive-coefficient coexistence discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1798038006563049) and [large-d birthday directional maximizer](https://github.com/eliottcassidy2000/math/commit/9ac42eaca220b657a30af7042ef29e79338fd94e). The latter proves hyperplane dominance for the birthday coefficient asymptotic ratio. Here the entire positive coefficient cone (including equality and coefficient ratios depending on q) has an exact phase transition for all sufficiently large q. The cutoff below is deliberately conservative; small dimensions are not decided by this argument.

Let q=2^d, m=q-1, H the normalized Walsh involution on the q group elements. Work on W={x_0=0,sum x_i=0}, unit Euclidean sphere. H preserves W. Define S(x)=sum x_i^3 and F=A S(x)+C S(Hx), A,C>=0, max(A,C)>0. Let u_i be the normalized simplex spike at any nonzero i, with high coordinate sqrt((m-1)/m) and m-1 equal low coordinates -1/sqrt(m(m-1)). Direct calculation gives
    U=S(u_i)=(m-2)/sqrt(m(m-1)),
    V=S(Hu_i)=2/sqrt(m(m^2-1)).
The Walsh spike is the two-level hyperplane/complement split. For q>=2^36,

    max F = max(A,C) U + min(A,C) V.

All maximizers are exactly the m ordinary simplex spikes when A>C, the m Walsh simplex spikes when C>A, and all 2m spikes of both types when A=C. Minima are their negatives. This is uniform even when A,C vary with q.

## Proof, uncertainty forces every maximizer very close to some spike

Normalize max(A,C)=1. Write y=Hx, and let X,Y be the coordinates of |x|,|y| respectively that exceed epsilon=q^(-1/6). They each have size <=epsilon^(-2). Their coordinate masses are a=sum_X x_i^2 and b=sum_Y y_i^2. By the elementary two-orthogonal-projection bound,
    a+b <= 1+||P_X H P_Y|| <= 1+sqrt(|X||Y|/q) <= 1+epsilon.
For completeness the block Gram operator of the joint restrictions has diagonal blocks projections of norm at most one and off-diagonal norm at most ||P_X H P_Y||, giving the bound. The second inequality is the Frobenius norm bound using constant Walsh entry magnitude q^(-1/2).

Put M=max_i(x_i,y_i), the largest *positive* entry. On X and Y, cube sums are <=M times the corresponding squared mass (negative entries cause no problem), and on their complements <=epsilon times squared mass. Therefore
    F <= M(1+epsilon)+2epsilon.
A maximizer has F>=U by either type of candidate, since V>0. So
    M >= (U-2epsilon)/(1+epsilon) >= U-3epsilon.
At q>=2^36, epsilon<=1/64, U>=.999 and more precisely U>=1-3/m. Hence M>1-3/64-3/m, and after interchanging A,C and x,y if necessary, x has this positive entry. The inner product c=<x,u_i>=M/sqrt((m-1)/m) >=M. Write x=c u_i+t v with t=sqrt(1-c^2), ||v||=1, v perpendicular to u_i in W (unless t=0). In particular t<.31. Put h=||Hu_i||_infty <=2/sqrt(q)<.001. Then S(Hx)<=||Hx||_infty <=h+t and S(x)<=1, so F>=U forces A>=U-h-t. This also handles arbitrarily small input coefficients: the candidate's own coefficient cannot be small.

## Local proof with constants independent of dimension

There is no linear term in either skewness expansion. The square of each of u_i and Hu_i, on the nonzero palette, is a linear combination of the respective vector and the constant vector because both have two levels. Both dot products against the corresponding tangent vector vanish. Also v_i=0, so sum_j (u_i)_j v_j^2 is negative. Consequently
    F(u_i)-F(x)
      >= A U(1-c^3) - 3 C c t^2 h - (A+C)t^3
      >= t^2[A U-3h-2t]
      >= t^2[U^2-(U+3)h-(U+2)t] > 0
whenever t>0. The first inequality drops the nonnegative term C V(1-c^3), and uses |S(v)|,|S(Hv)|<=1. Since c>=0, 1-c^3>=t^2. The last bracket is strictly positive with U>=.999, U<=1, h<.001 and t<.31 (at least .998001-.004-.93). It contradicts maximality except at t=0. Hence every maximum is an ordinary or Walsh spike. Compare their values AU+CV and AV+CU using U>V at these q. The proof uses no asymptotic numerical sphere search.

## Consequences

For the A S(x)+B sum_line x_i x_j x_k version use C=sqrt(q) B/6. The global switching surface is exactly B/A=6/sqrt(q) for q>=2^36, including ratios on or arbitrarily close to the surface. This is distinct from the local metastability thresholds. In the birthday problem the known large-q coefficients put it on the hyperplane side, but this theorem covers the previously unresolved global equal-coefficient coexistence problem. It concerns the cubic, not arbitrary bias radius or actual prime increments.

## Older archives as exact mechanisms

* [Crypto220 hidden-basis gluing and Potts seam](https://github.com/eliottcassidy2000/math/blob/47266ef8e672d07f73a8535ab6bd61069b63c286/research/littlewood-crypto220-hidden-basis-gluing-tree-cycle-potts.md): same mutually unbiased bases; here small support overlap rather than postselection weight forces localization.
* [Session76 Paley11 named guards/frame](https://github.com/eliottcassidy2000/math/blob/47266ef8e672d07f73a8535ab6bd61069b63c286/05-knowledge/results/session76_quantum_named_guards_20261027/frame_and_design.md): the pairwise coherence parameter is not sufficient to infer arbitrary basis structure, but it is exactly enough for the projection norm bound in this known Walsh setting.
* [Lonely-runner Gabor zero-column trienerment](https://github.com/eliottcassidy2000/math/blob/47266ef8e672d07f73a8535ab6bd61069b63c286/07-reflections/lrc-gabor-zero-column-trienerment-s542b.md): time-frequency support localization gives an explicit dual-axis obstacle. This proof converts that obstacle to a global optimizer, without assuming a general LRC connection.
