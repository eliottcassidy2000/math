# One finite and one dilute Ferrers strip: a capped resolvent with a new atom

The [unequal finite-width solver](slack_seminar_ferrers_fixed_width_exact_dual_solver_20261210.md) uses two cutoffs, one per side. When just one strip becomes dilute, the limit is **not** obtained simply by dropping that side's distribution tail. A positive atom appears at the capped price 1/2, and its mass is exactly the size of the still-unfilled right marginal interval. The mixed problem reduces to one scalar cutoff and a linear resolvent. The size of the new atom gives the exact first cost of making the dilute side wide but finite again.

For the local shield optimization, let the left exterior bank have relative width K>0 and let the right width tend to infinity. Write ψ(g)=1−√(1−g) and define

    G(s) = 0                  for s≤1/2,
           1−1/(4s²)          for s>1/2,
    k(s) = G'(s) a.e. = 1_(s>1/2)/(2s³).

For a core profile γ on [0,1]² write d_L=(u−row γ)_+ and d_R=(v−col γ)_+. The mixed objective is

    C(K,∞) = inf [∫∫ ψ(γ) + K ∫ ψ(d_L/K) + 1/2 ∫ d_R],    (1)

with d_L>K inadmissible. This is the limit of the [finite-width law](https://github.com/eliottcassidy2000/math/commit/a07713565b6521745332e684daead9f2c9ab7515); to reprice the right side at finite W replace the last term by W∫ψ(d_R/W). The formulas concern the leading shield coefficient. They do not claim optimal microscopic refresh masks.

## The one-cutoff solution

There is a unique S>1/2, with S≤(1/2)√((1+K)/K). The left price law is f(s)ds on [0,S], with **no** atom at zero. The right price law is

    ν_R = a δ_0 + h(t) dt + ρ δ_(1/2),                     (2)

where h is on [0,1/2] and both a and ρ are positive. Use T_LR and T_RL for the operators that integrate k(s+t) over the right and left intervals respectively. For f on [0,S] put

    J_0 f = ∫ G(s) f(s) ds,     J_h f = ∫ G(1/2+s) f(s) ds,
    R = (I−T_LR T_RL)^(-1),    A = R k,   B = R k(·+1/2).

For each trial S, solve only two linear scalar equations for a and ρ:

    f = (K+a) A + ρ B,
    a = J_0 f,    ρ = 1−J_h f.                              (3)

Then choose S by the single equation ∫ f=1. The density h is T_RL f; its mass is automatically 1−a−ρ. The distribution quantiles μ_L, μ_R give

    γ(u,v)=G(μ_L(u)+μ_R(v)),   d_L(u)=K G(μ_L(u)),
    d_R(v)=(v−1+ρ)_+.

Thus (1) is exactly ∫∫ψ(G(s+t))dν_L(s)dν_R(t)+K∫ψ(G(s))dν_L(s)+ρ²/4. The second positive right atom, not the zero-price atom, governs the last term.

## Why the equations are sufficient and have a unique solution

The convex conjugate H of ψ on [0,1] has derivative G (explicitly H(s)=0 for s≤1/2 and H(s)=s−1+1/(4s) for s>1/2). A linear strip of marginal cost 1/2 caps its dual price by 1/2. Thus use the [usual separable convex dual](https://web.stanford.edu/~boyd/cvxbook/) with left prices μ_L≥0 and right prices 0≤μ_R≤1/2, maximizing

    ∫u μ_L + ∫v μ_R
      − ∫∫H(μ_L+μ_R) − K∫H(μ_L).

It suffices to bound μ_L by any cutoff larger than (1/2)√((1+K)/K), because at or past that threshold the supplied left demand is ≥(1+K)G(μ_L)≥1. Rearranging either price into increasing order raises the linear term without changing the other terms. The bounded monotone prices are compact by Helly selection; continuity yields a maximizer. First variations at zero, in the interior, and at the right cap respectively give oversupply, equality, and possible right deficit. Inserting the slot minimizers makes the dual and primal values equal. Strict convexity fixes the unique inner profile and the left strip rate.

The left upper endpoint exceeds 1/2: otherwise both prices are at most 1/2, and no left row could reach demand near one (its inner supply is ≤G(1)=3/4 and its left strip supply is zero). Let B_L(s)=∫G(s+t)dν_R(t)+KG(s) and B_R(t)=∫G(s+t)dν_L(s). Each is continuous and strictly increasing on its active positive-price interval: the relevant opposite law has positive mass where G' is positive (for the left use the right atom at 1/2; for the right use left prices above 1/2). Indeed B_R(1/2)<1 by boundedness of the left price, so the right atom at 1/2 has mass ρ=1−B_R(1/2)>0. B_R(0)>0 from left prices above 1/2; B_L(0)=0 because all right prices are at most 1/2. On the free interior the budget function is the price CDF. Differentiating gives

    f=(K+a)k + ρ k(·+1/2) + T_LR h,    h=T_RL f.

Also B_R(0)=J_0 f and B_R(1/2)=J_h f, which proves (3). The derivatives exist almost everywhere; the finite right atom yields the displayed translation in k, not a singularity in the left CDF. Conversely take a solution with ∫f=1. The restrictions in (2) are then legitimate probability laws: at the normalization solution ρ=1−J_h f>0, and all densities and the zero atom are nonnegative. Equivalently one may enforce a,ρ≥0 when selecting the scalar root. The CDF identities give complementary slackness and certify optimality. The left price above 1/2 is recovered from the left strip rate by strict monotonicity of G. Those left rows identify *every* right price from the inner rate, again by strict monotonicity. Knowing a positive right atom at 1/2 then identifies the remaining positive left prices as well. This proves uniqueness including S.

For a direct check on the proposed computation, the full half-line operator T with kernel k(s+t) has ||T²||_∞<1. For s≤1, a uniformly positive part of its integration lies at t∈[1,2], where T1(t)≤1/4; for s≥1 already T1(s)≤1/4. Thus the truncated composition has a convergent Neumann inverse. The full solution F=(I−T)^(-1)k is integrable: from boundedness and the kernel bound one gets F(s)=O(s^(−2)) for s≥1. Integrating its equation yields ∫GF=1, using ∫k=1 and ∫_0^∞k(s+t)ds=1−G(t). Hence J_0 A<1 for every finite S by dominance by F and strict loss of its positive tail. The determinant of the two scalar atom equations is

    (1−J_0 A)(1+J_h B)+(J_0 B)(J_h A)>0.

So determining the atoms never requires a nonlinear atom solve at a fixed candidate cutoff. This is the mixed counterpart of the [equal finite-width and zero-width resolvent](gauss_ferrers_equal_finite_width_resolvent_20261210.md).

## Widening just the right side

For W→∞ with K fixed, uniformly for 0≤d≤1,

    W ψ(d/W) = d/2 + d²/(8W) + O(W^(−2)).

The left term and the positive-part deficit maps are unchanged. The mixed objective is strongly convex in γ because ψ''≥1/4. The first perturbation ∫d_R² is Lipschitz in the L² norm (row/column integration and positive part are contractions there, and 0≤d_R≤1). Comparing the mixed minimizer and the reoptimized finite-W minimizer, the former inequality gives squared profile distance O(W^(−1)) times their distance plus O(W^(−2)), hence distance O(W^(−1)). Reoptimization therefore changes the first correction by only O(W^(−2)). Integrate (v−1+ρ)_+² to obtain the exact directional tariff

    C(K,W) = C(K,∞) + ρ(K)^3/(24W) + O_K(W^(−2)).         (4)

It is the *upper atom* which sets this tariff. For K=1, midpoint diagnostics give C(1,∞)≈0.34710 and ρ³/24≈0.00253. The numerical coefficient difference W[C(1,W)−C(1,∞)] is about 0.00253 at W=20 and W=100; this is a grid check, not a certified decimal for the continuum law.

```js
const G=x=>x>.5?1-1/(4*x*x):0,psi=x=>x>.5?1-1/(2*x):0;
function solve(KL,KR,N){const U=Array.from({length:N},(_,i)=>(i+.5)/N),L=U.map(()=>0),R=U.map(()=>0),BL=.5*Math.sqrt((1+KL)/KL), BR=KR===Infinity?.5:.5*Math.sqrt((1+KR)/KR);
for(let r=0;r<19;r++)for(const [X,Y,K,B] of [[L,R,KL,BL],[R,L,KR,BR]])for(let i=0;i<N;i++){
 let lo=0,hi=B;for(let it=0;it<22;it++){let s=(lo+hi)/2,z=0;for(const t of Y)z+=G(s+t);
 let supply=z/N+(K===Infinity?0:K*G(s));if(supply<U[i])lo=s;else hi=s;}
 X[i]=(lo+hi)/2;
}
let val=0,r0=0,rh=0,d2=0;for(let i=0;i<N;i++){let rad=0;for(let j=0;j<N;j++){val+=psi(L[i]+R[j])/(N*N);rad+=G(R[i]+L[j])/N;}
val+=KL*psi(L[i])/N;let d=Math.max(U[i]-rad,0);
if(KR===Infinity){val+=.5*d/N;d2+=d*d/N;}else val+=KR*psi(R[i])/N;
if(R[i]<1e-6)r0++;if(R[i]>.499999)rh++;
}
return {KL,KR:String(KR),N,val,SL:L[N-1],SR:R[N-1],r0:r0/N,rh:rh/N,derivative:d2/8};
}
for(const [a,b] of [[1,Infinity],[1,20],[1,100]])console.log(solve(a,b,192));
```
