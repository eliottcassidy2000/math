# Exact unrestricted d5 Frobenius boundary transition at |beta|²=15/4 (pass 167)

Directory 000106: operational technology excluded. Independent strengthening of [global antipodal optimum](https://github.com/eliottcassidy2000/math/commit/7c01a464364a5424627c296642effa53f9b0ba2b) and [zero-minor boundary](https://github.com/eliottcassidy2000/math/commit/31524a492345ec68a4f794a5ae320eaaeec04154). The true phase at which a zero Plücker minor can be globally optimal is now exact, distinct from the earlier two-family crossover3.7243.

For U with two unit-circle eigenspaces, rank-two in dimension5, write B=|beta|² in (0,4], K=9/B−2. Normalized degree-two variance has GLOBAL minimum

    V = (9−2B)/(450−60B)

whenever 15/4<=B<=4. For B>15/4 unique optimal edge magnitudes are the duplicated-pole weighted triangular ring (the boundary stratum). At B=15/4 a continuous family of optimal spectra occurs:
for any centered unit v∈R^5 with sum v_i³=0,

    e_ij=(2−(v_i−v_j)^2)/15, i!=j,  p_i=(7−5v_i²)/15.

All are realizable minor weights of rank-two projections, exhaust optimum; boundary and interior coexist. For 0<B<15/4, NO global minimizer can have a zero minor. Exact global value in this interior regime remains to be found.

## General-parameter dual lower
Use x=e−1/10 and edge incidence A0 (to avoid confusion with scalar B). Metric T=I+C'A0^T A0 on sum-zero edge vectors, C'=3/B−1=(K−1)/3. It multiplies row subspace by K. As in pass166 choose null v, s=sum v, z=s², t=1−z/5, v=(s/5)1+sqrt(t)u, centered unit u. Moments M_j. Define w_ij=u_i u_j+1/20, a=A0^T u, W=w+(M3/3)a. Exact dual formulas:

    ||a||_*²=3/K, <w,a>_* = −M3/K,
    ||W||_*²=13/24−1/(15K) −(5K−2) M4/(6K) − M3²/(3K).

Affine constraints unchanged: <x,a>=−2s/(5 sqrt(t)); <x,W>=[(5+3z)/100−(2s sqrt(t)/15)M3]/t. If 15/4<=B<=4, then 1/4<=K<=2/5 and M4 coefficient nonnegative. Use universal M4<=1/2+M3²/2 from previous variance lemma. Then

    ||W||_*² <= C0−c0 M3²,
    C0=(5K+4)/(40K), c0=(5K+2)/(12K).

Orthogonal Bessel and the same completed square yield

    F >= [(4K/75)z t+(5+3z)²/(10000 C0)−4zt/(225 c0)]/t².

Let V_b=1/(400 C0)=K/[10(5K+4)]=(9−2B)/(450−60B), D0=4K(5K−2)/[75(5K+2)]<=0. Difference lower-bound−V_b numerator is

    z[(8/5)V_b+D0] + z²[(8/25)V_b−D0/5].

Both coefficients strictly positive in K∈[1/4,2/5] (first after factoring 4K/75 has numerator 25K²+25K−2>0). Thus global >=V_b, attained by boundary construction. Equality forces z=0,M3=0. For K<2/5 it also forces M4=1/2 and opposite-two-coordinate null, hence zero-minor optimal chart.

## Critical continuum
At K=2/5 (B=15/4) the M4 coefficient is zero, allowing every centered unit v with p3=0. Bessel equality forces x=(2/15)T^−1 w, giving exactly e_ij formula stated. E the symmetric zero-diagonal matrix of e has
E=(2J−v²1^T−1(v²)^T+2vv^T−2I)/15.
Its restriction to 1-perp is nonpositive with kernel span v, and E v=0 by p3=0. Row sum p as above, 1^T E1=2. Thus G=pp^T−2E positive semidefinite rank3: on the hyperplane p⊥, E is negative semidefinite rank3, and G kills 1; equivalently Schur complement of E along 1 gives −G/2. Diagonal G=p_i², so G yields weighted Bloch vectors with zero sum and positive weights, hence a legitimate ranktwo projection. Nonnegativity e follows (v_i−v_j)²<=2. This proves all realizations and equality exhaustion. v=(1/2,−1/2,1/2,−1/2,0) gives all positive e; v=(1,−1,0,0,0)/sqrt2 gives duplicate-pole boundary. Both same optimal value V=1/150.

## Why boundary impossible below 15/4
At critical C'=−1/5, the above four-nonzero v chart has diagonal D=(M4−1/5)/9=1/180. Its normalized variance for larger C' is the critical value plus (C'+1/5)/180. Boundary optimum derivative dV_bnd/dC'=6/[5(9+15C')²]≥2/135>1/180 throughout C'∈[−1/5,0]. Thus this fixed feasible interior chart strictly beats every zero-minor chart for B∈[3,15/4). For C'>0 (B<3), boundary min≥1/90>equal bipyramid9/1250. Hence all below threshold have only interior global optimizers. There is no ambiguity from the earlier two-family crossing: other interior shapes are decisively needed.

## Atlas roots
- [Adaptive mass lattice dead zone](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-mass-lattice-third-order-dead-zone.md): a retuning coefficient can hit exactly zero and open a continuum.
- [Cyclic intermediate norm fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-intermediate-norm-fibers-by-divisors.md): preserve an actual null-fiber profile.
- [Convex pinwheel factor seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convex-pinwheel-seams-and-factor-pairs.md): boundary chart versus interior geometry.

The critical value 15/4 emerges from the 5K−2 coefficient, not from a presumed Platonic cutoff. It is a rigorous finite unrestricted variance transition, and does not assert an arithmetic shtuka or Fermat-prime theorem.
