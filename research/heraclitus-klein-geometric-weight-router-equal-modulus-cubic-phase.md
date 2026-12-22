# Geometric-weight Klein router: equal-modulus cubic phase, exact optimum for both arrival-memory families

2026-12-22. Extends [Shannon's weighted phase theorem for gamma<=1](https://github.com/eliottcassidy2000/math/blob/8fb734727a7b8db9bb946ba36ae5142b99978707/research/shannon-klein-portal-weighted-two-parameter-router-renewal-phase-law.md), [Weil's two-parameter one-bit proof](https://github.com/eliottcassidy2000/math/blob/b81bb356ff8589a18ff54748c0a0fdd4490131a7/research/weil-klein-panel-two-parameter-arrival-router-optimum-and-large-clique-asymptotic.md), [our original one-bit router](https://github.com/eliottcassidy2000/math/blob/57b28cfd8fec68d1506022c9d8b59467bf4176ca/research/heraclitus-klein-panel-one-arrival-bit-exact-router-optimal-allocation.md), and [Neményi's geometric-continuation weighted reversible walk](https://github.com/eliottcassidy2000/math/blob/59f8a3be270450ff8069d028beddd278b0d8e1b9/research/nemenyi-star-klein-continuation-weighted-optimal-gap.md). The missing actual geometric target has gamma≈189.58, well outside the preceding gamma<=1 rectangle. Its optimum is a different phase: all three nonconstant shore roots have equal modulus, also balancing the slowest complementary incidence mode.

**Exact optimal absolute gaps for the actual geometric-continuation stationary measure, within the corresponding full two-parameter incidence-uniform one-tick arrival classes**:
- forgetful two-role router (kappa=2/7): 0.99453364183235...;
- actual entering-line nonbacktracking renewal (kappa=1/6): 0.99453603787774....

Both are much larger than geometric-measure reversible optimum ≈0.927375498459. No claim for arbitrary temporal lifts, general stationary weights, or all possible rational continuation counts.

## Exact mass and parameter reduction

Scale weights by two to integers: exterior per node w5=51675, active and ordinary inactive w6=91434555, rare inactive w7=1398390494715. Then portal mass a=15w6=1371518325, inactive mass b=4049w6+31w7=43720323849360, exterior mass c=140w5=7234500. Let alpha=a/b, gamma=a/c≈189.58, epsilon=c/b=alpha/gamma. Preserve the exact weighted projected marginal using the two arrival roles with proportions f and 1−f at each portal. Both shores allowed to renew; B averages with target inactive weights, C renews by the named line incidence (optionally excludes its entering line), then averages each K4. Cross-flow t (normalized by total portal mass) satisfies 0<=t<=min(f,1−f). Since the exterior exit probability q=gamma(1−f)<=1, f≥1−1/gamma>1/2. Put
    q∈[0,1], p=alpha f=alpha−epsilon q,
    r=q−gamma t ∈ [0,q]   (exterior renewal probability).
These coordinates exhaust the feasible two-parameter family for this target; the inactive renewal is automatically nonnegative.

The quotient nontrivial cubic, from elimination of the two arrival roles, becomes Z(λ)=λ³+Aλ²+Bλ+C with
    A=p+q−1,
    B=p(q−1)+epsilon q−(1+epsilon)r = B0−(1+epsilon)r,
    C=epsilon q²−alpha r.
Indeed substitute t=(q−r)/gamma into the prior cubic (λ−1)(λ+p)(λ+q)+t[(alpha+gamma)λ+alpha gamma]. The complementary positive incidence root is the solution of
    Q(λ)=λ²−(1−q)λ−kappa r.
The 20 ordinary line-kernel modes and every nonconstant incidence factor are bounded by this root; for the incoming-line router the signed eigenvalues are ±1/6 and their quadratic roots have modulus no larger than the positive kappa root by the triangle inequality. Clique and bundle averaging give only zeros in the remaining directions. These are the literal incidence factors of the old graph; the change is the mass, not added edges.

## The exact optimum: three constraints bind

Let rho>0 be the target spectral radius. Necessary conditions for Z's roots to have modulus ≤rho are C≤rho³ (product) and Z(−rho)≤0 (real cubic evaluated outside its root disk). The latter follows by pairing complex-conjugate factors and examining real factors. The incidence constraint is Q(rho)≥0, i.e. r≤r_Q.

For rho near our claimed solution, (1+epsilon)rho−alpha>0. As functions of r with q held fixed, Z(−rho) is strictly increasing. Substitute the smallest r allowed by the product constraint, even if it is negative: r_min=(epsilon q²−rho³)/alpha. The sign condition gives B(r_min)≥A rho (because the constant and −rho³ cancel). Thus every feasible router must satisfy
    r_min(q,rho) <= r_Q(q,rho)=rho(rho+q−1)/kappa
    r_min(q,rho) <= r_equal(q,rho)=(B0−A rho)/(1+epsilon).
No relaxation of a rationality or incidence mark is being used for the constructive side.

At the optimum both inequalities bind. The exact solution (q*,r*,rho*) solves
    C=rho³, B=A rho, r=r_Q,
with q in the corresponding rational bracket below. Then
    Z(λ)=(λ+rho)(λ²+(A−rho)λ+rho²).
At these parameters |A−rho|<2rho, so the conjugate pair and negative real root have the SAME modulus rho. Q(rho)=0 too. This attains the complete-spectrum lower bound from the two necessary inequalities.

To prove optimality, define D_Q=r_min−r_Q, D_E=r_min−r_equal. In a small neighborhood of rho* (say .00546<rho<.00548), throughout 0≤q≤1,
    ∂_q D_Q=2q/gamma−rho/kappa<0,
    ∂_q D_E=2q/gamma−(alpha+2epsilon−2epsilon q−(1−epsilon)rho)/(1+epsilon)>0.
At q=q*, both differences strictly increase when rho is decreased: ∂_rho D_Q=−3rho²/alpha−(2rho+q*−1)/kappa<0, ∂_rho D_E=−3rho²/alpha+A/(1+epsilon)<0. Hence for any sufficiently close smaller rho, at q≤q* the first difference stays positive and at q≥q* the second stays positive. No smaller radius in that neighborhood is possible. Any hypothetical much smaller radius would also satisfy a radius within that neighborhood, so this proves the global minimum of SLEM within the stated two-parameter family. Not just a local numerical optimization or a positive-root comparison (the latter fails in this phase).

For existence with the actual rational masses: fix q near .9953-.9958. Solve B−A cbrt(C)=0 in r∈[0,10^-4]; C>0 and A<0, so its derivative −(1+epsilon)+A alpha/(3 C^(2/3))<0, with a positive sign at zero and negative at the upper endpoint. This gives a continuous unique r(q); its derivative is negative (the partial q derivative is B0'−A' cbrt(C)−A·2 epsilon q/(3 C^(2/3))<0, using the indicated bounds). Thus rho(q)=cbrt(C) increases. At the two q endpoints proved by exact integer signs, Q(rho(q)) changes sign, so the intermediate value theorem gives the triple binding solution. The earlier monotonic lower bound proves uniqueness. The bounds also directly imply feasibility, since r is tiny and 0<q<1.

## Certified parameter brackets

All decimal bounds here are integer multiples of 10^-12:
| kappa | q* bracket | r* bracket | rho* bracket |
| --- | --- | --- | --- |
|2/7|.995742750927 to .995742750976|.000023132981 to .000023132983|.005466358167 to .005466358169|
|1/6|.995312627538 to .995312627587|.000025459539 to .000025459540|.005463962122 to .005463962123|

These brackets certify both gap comparisons above, the |A−rho|<2rho test and Q's binding root. The exact optimum is defined by the algebraic system, not by rounded allocation values. Unlike the gamma<=1 case, crude monotonicity of the positive macro root is NOT sufficient here; the determinant modulus and negative real-root condition are both needed. Here the complex pair and negative root have equal magnitude rather than one positive slow root.

## Three archived mechanisms

- [Cubic spectral crossover for rational isogeny return geometries](https://github.com/eliottcassidy2000/math/commit/61e8c5632542cadc25aaaec49eba05fc73dee377) derives an actual fiber spectral edge rather than using a single coarse return rate. Our cubic is a different physical arrival/renewal process; the entire signed spectral edge matters.
- [Three-pin original Gilbreath crown](https://github.com/eliottcassidy2000/math/commit/a55525b31ceae481d2c918b7a0b9c01718735315) separates positivity and independent guarded shores using the actual marked components. Our two monotone necessary inequalities likewise guard different sides of q* and must hold simultaneously; no prime completion is inferred.
- [Farey Vieta norm roots and first local split at23](https://github.com/eliottcassidy2000/math/commit/dddd23afaeab81c5f1bd5fdf34abe6b5587fbbec) retains a product-of-roots invariant in a marked mutation. Here the exact cubic constant C prices the product of three eigenvalues but alone is insufficient: the sign of Z(−rho) supplies the additional spectral gate.

## Rational enclosure replay (JS function body)

No floating calculation is used to establish the brackets: sign of B−A cbrt(C) with A<0 is tested by comparing cubes of rational magnitudes, and cube roots and the incidence sign are enclosed in integer intervals. Initial q intervals, 12-digit bisection, and the monotonic r(q) bound give the displayed final rectangles.

```js
const D=1000000000000n,a=1371518325n,b=43720323849360n,c=7234500n;function terms(Q,R){let P=a*D-c*Q,A=P+b*(Q-D),B=P*(Q-D)+c*Q*D-(b+c)*R*D,C=c*Q*Q-a*R*D;return{A,B,C}}function equalSign(Q,R){let {A,B,C}=terms(Q,R);if(A>=0n||C<=0n)throw Error("bracket domain");if(B>=0n)return 1n;return (-A)**3n*C*D-(-B)**3n*b}function equalR(Q){let lo=0n,hi=100000000n;if(equalSign(Q,lo)<=0n||equalSign(Q,hi)>=0n)throw Error("r bracket");while(hi-lo>1n){let m=(lo+hi)/2n;if(equalSign(Q,m)>0n)lo=m;else hi=m}return [lo,hi]}function cube(Q,R){let {C}=terms(Q,R),lo=0n,hi=D/100n;while(hi-lo>1n){let m=(lo+hi)/2n;if(b*m**3n>=C*D)hi=m;else lo=m}return [lo,hi]}function line(Q,R,X,kn,kd){return kd*(X*X-(D-Q)*X)-kn*R*D}let out=[];for(let [kn,kd,lo0,hi0] of [[2n,7n,995742700000n,995742800000n],[1n,6n,995312600000n,995312700000n]]){function sign(Q){let [rl,rh]=equalR(Q),xl=cube(Q,rh)[0],xh=cube(Q,rl)[1],min=line(Q,rh,xl,kn,kd),max=line(Q,rl,xh,kn,kd);return min>0n?1:max<0n?-1:0}let lo=lo0,hi=hi0;if(sign(lo)!==-1||sign(hi)!==1)throw Error("bracket");while(hi-lo>1n){let m=(lo+hi)/2n,k=sign(m);if(k===0)break;if(k>0)hi=m;else lo=m}let r=[equalR(hi)[0],equalR(lo)[1]],rho=[cube(lo,r[1])[0],cube(hi,r[0])[1]];out.push({k:String(kn)+"/"+String(kd),q:[lo,hi].map(String),r:r.map(String),rho:rho.map(String),gap:[D-rho[1],D-rho[0]].map(String)})}return out
```
