# A finite error bound for the heterogeneous guard clock

This continues [Neményi's heterogeneous completion limit](https://github.com/eliottcassidy2000/abstract-structures/blob/325110093f2ecaa2f0ce761ad5fffcc3ead613c2/abstract-concepts/gilbreath-after-span-heterogeneous-erasure-window.md). Fix a marked-safe head. At each later independent draw p at most one hole is hit, and each of the j named holes has probability b_p of being hit. Hole i has remaining demand r_i in {1,...,R}. Write t=Σ b_p, S_d=Σ b_p^d, I_i for the unfinished indicator, u_i=E I_i, λ=Σ u_i and W=Σ I_i. Everything is for random CRT phases conditional on the head, not frequencies of consecutive prime patterns.

## Finite bound, even for the named process

The law of the entire named vector I is at total variation distance at most **λ−Var W** from the product of independent Poisson(u_i) laws. This also bounds the distance for *any* deterministic grouping of the named coordinates, in particular the full joint vector of unfinished counts by demand class.

To construct the coupling, first draw the independent binary tape A of whether each draw hits i. Conditional on I_i=1, A has its product law truncated at |A|≤r_i−1. Couple this to the unconditioned tape using shared sequential uniforms. At any step, the conditional probability of a 1 given its truncated past is at most b_p: having a 1 now only reduces the allowed number of successes in the independent future. This gives a conditional tape A' coordinatewise below A. At a draw with no i hit, draw the remaining outcome from the original categorical law conditioned on not hitting i, using the *same* outcome for both tapes whenever both have no i hit. These supplemental outcomes can be sampled independently of the two tapes. Every other hole receives all its original hits and possibly more, so its new unfinished indicator is ≤ its old one.

Here is the finite bound directly. For a test in [0,1] on the named vector, solve the product Poisson Stein equation with the immigration-death process of unit death rates and immigration rates u_i, by integrating the centered transition expectation with a minus sign over time. An extra initial coordinate particle survives to time s with probability exp(−s), independently of all other particles. A second forward difference of the solution is therefore bounded by ∫_0^∞ 2exp(−2s) ds=1. In the expected generator, pair immigration of type i with the type-i death term by conditioning on I_i=1. The two arguments of the first difference are the unconditioned vector and the conditional vector with its i particle removed. The coupling orders them coordinatewise, so the first-difference discrepancy is bounded by their expected difference in total count. Summing with weights u_i gives Σ_i u_i E[W−(W conditioned on I_i=1 minus 1)]=λ−Var W. This is the finite discrete immigration-death specialization of the [Poisson-process Stein method](https://projecteuclid.org/journals/annals-of-probability/volume-32/issue-3B/Steins-method-Palm-theory-and-Poisson-process-approximation/10.1214/009117904000000027.full).

## Exact first correction to the pair factorization

Let h_s(t)=Pr(Pois(t)=s−1)/Pr(Pois(t)<s). Uniformly for fixed R, t≥1 and sufficiently small maximum b_p, distinct holes satisfy

    E[I_i I_l]/(u_i u_l) = 1 − S_2 h_(r_i)(t) h_(r_l)(t) + O_R(S_3+S_2²),

provided S_2 is small. Thus the leading covariance correction, after dividing by marginals, is an outer product in the named debt coordinates. It is negative and depends on the boundary atom fraction, not the deficit count by itself.

Proof: for d fixed named holes and exact small counts a_i with m=Σ a_i, expand the three factors in the exact coefficient from Neményi's note. The no-hit factor is exp(−dt)[1−d²S_2/2+O_d(S_3+S_2²)]. The sum C of the reweighted entries b_p/(1−db_p) is t+dS_2+O_d(S_3). In sampling m entries with replacement at probabilities proportional to those entries, the disjointness probability is 1−binom(m,2)S_2/t²+O_(m,d)(S_3+S_2²). The remainder follows by the union bound on intersections of collision events: collisions sharing one index involve the third moment, and disjoint collisions involve the square of the second moment. Thus the relative coefficient correction is S_2[−d²/2+dm/t−m(m−1)/(2t²)]. For d=2 subtract the two single-hole corrections, leaving −S_2(1−a_i/t)(1−a_l/t). Summation against the two independent truncated Poisson counts factors this last expression. For truncation below r, the truncated mean is t[1−h_r(t)], giving the result.

In particular,

    λ−Var W = Σ_i u_i²
              + S_2[(Σ_i u_i h_(r_i))²−Σ_i u_i² h_(r_i)²]
              + O_R(λ²(S_3+S_2²)).

If λ is bounded in a CRT completion window, t≥log j−O(1): the no-hit product alone is exp(−t)(1+O(S_2)) for each hole. Since the distinct integer denominators of b_p are at least j, S_2=O(1/j), S_3=O(1/j²), and max u_i=O_R((log j)^(R−1)/j) by the monotone Poisson lower tail. Consequently the class-vector approximation has total variation O_R((log j)^(R−1)/j), allowing constants depending on the bound for λ. Replacing exact marginal means by the Poisson-tail means changes this guarantee by O_R(λS_2). The displayed measured error can be sharper, especially in the one-hit case.

### Algebra check: 300 equal-draw controls

Equal b is a coefficient test for the same mutually exclusive occupancy model, not a claim that CRT denominators repeat. At t=4 with demands 1 and 2 the joint/marginal ratios are 0.9871772085 vs 0.9872000000 (1,000 draws), and 0.9935942709 vs 0.9936000000 (2,000 draws). Reverse loops implement a truncated exact transition up to floating arithmetic. The proofs above do not rely on this numeric check.

~~~js
function replay(){
function pass(N,t,rx,ry){
const p=t/N,Z=new Float64Array(rx*ry);Z[0]=1;for(let step=0;step<N;step++)for(let i=rx-1;i>=0;i--)for(let j=ry-1;j>=0;j--)Z[i*ry+j]=(1-2*p)*Z[i*ry+j]+(i?p*Z[(i-1)*ry+j]:0)+(j?p*Z[i*ry+j-1]:0);
function bin(r){let x=(1-p)**N,s=x;for(let k=1;k<r;k++){x*=((N-k+1)/k)*p/(1-p);s+=x}return s}
function h(r){let x=1,s=x;for(let k=1;k<r;k++){x*=t/k;s+=x}return x/s}
let rat=Z.reduce((a,b)=>a+b,0)/(bin(rx)*bin(ry));return [rat,1-t*t/N*h(rx)*h(ry)];}
let max=0;
for(let t of [1,2,4,8])for(let r=1;r<=5;r++)for(let s=1;s<=5;s++)for(let n of [1000,2000,4000]){
const [actual,approx]=pass(n,t,r,s);if(!(actual<1))throw Error("positive covariance");
max=Math.max(max,Math.abs(actual-approx)*n*n);
}
return {checks:300,maxScaledRemainder:max,sample:pass(1000,4,1,2),double:pass(2000,4,1,2)};
}
console.log(replay());
~~~
