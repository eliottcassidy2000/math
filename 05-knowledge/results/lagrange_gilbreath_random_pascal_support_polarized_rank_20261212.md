# Random Pascal support has a polarized mean and Gaussian dimension fluctuations

[Hardy's nested optimum](https://github.com/eliottcassidy2000/math/blob/5bec883f169fe727dcb70d056829ec6bbd3d0654/05-knowledge/results/hardy_gilbreath_dyadic_extinction_nested_optimal_supports_20261212.md) chooses the sites of a ternary zero run to support many independent extinct patterns. Here each site is instead independently allowed with probability q in (0,1). The expected dimension profile is precisely a cumulative binary erasure polarization profile (the AND/OR maps in [Arıkan's channel polarization](https://arxiv.org/abs/0807.3917)). The typical dimension around that profile has Gaussian fluctuations, even at nondyadic fractions of the extinction clock. This concerns the dimension of the F_2 space of allowed extinct patterns, not the extinction probability of a randomly drawn single word, and not prime contraction.

## Two halves

Let C(N,t) be the span of the first t binary Pascal columns at dyadic length N. Write R(N,t;S) for the dimension of codewords supported within S. With halves of length h, the code consists of (u,u) for t<=h with u in C(h,t), or (u,u+v) for t>=h with u free and v in C(h,t−h). Consequently, for half masks A,B,

    R(N,t;S) = R(h,t;A intersection B)                         (t<=h),
    R(N,t;S) = |A intersection B|+R(h,t−h;A union B)            (t>=h).

In the latter formula every admissible v on the union has a fiber of dimension |A intersection B|, regardless of v. Thus the rank splits into a previously accumulated contribution and one smaller problem, using an AND on the lower branch and an OR on the upper branch. All masks and rank increments produced by this single-branch recursion are increasing functions of the original availability bits.

## Exact mean, including limits not at a dyadic boundary

For a binary address in [0,1], start q_0=q; on each digit 0 choose q_(j+1)=q_j², and on digit 1 choose q_(j+1)=2q_j−q_j². Under uniform address bits this is a bounded martingale. Its successive differences have magnitude q_j(1−q_j), so martingale convergence forces its limit to be 0 or 1 almost surely. If A_q is the set of addresses with limit 1, put F_q(a)=Lebesgue([0,a] intersect A_q).

The recursion gives, for every N,t, E[R(N,t;S)]/N = F_q(t/N) **exactly**. Indeed the increments of the expected dimension, as t increases by one, are exactly the AND/OR parameter maps composed along the binary address of that increment, applied to q. The conditional mean of the limiting martingale on the associated dyadic interval is exactly that parameter, by bounded convergence. In particular F_q is strictly increasing and 1-Lipschitz, with derivative 0 or 1 almost everywhere. Both kinds of derivative have positive measure in every open interval: any such interval contains a dyadic subinterval whose conditional parameter is strictly between 0 and 1. The mean is not the straight line qa (for example F_q(1/2)=q²/2).

## Central limit theorem

For fixed 0<a<1 and t=floor(aN), the rank minus NF_q(a), divided by sqrt(N), converges to a centered normal with positive variance. Here is an explicit description of that variance. At dyadic truncation a_k=floor(2^k a)/2^k, the rank at cutoff Na_k is a sum of N/2^k independent, identically distributed copies of R(2^k,2^k a_k;S), by using equal lower-address classes as disjoint blocks and processing the first k split levels. Its normalized variance is V_k=Var(R(2^k,2^k a_k;S))/2^k. At the full cutoff the leftover rank comes entirely from a smaller code on N/2^k bits, each a deterministic AND/OR function of one such original block. Those reduced bits are independent. Changing one bit changes the allowable support rank by at most one, since adding one site can add at most one dimension. A Doob martingale over those independent reduced bits has conditional range at most one per increment, so the leftover variance is at most N/(4*2^k).

Apply the standard deviation triangle inequality to the rank at any two dyadic truncations, taking N large enough for both, to see that sqrt(V_k) is Cauchy (any later truncation differs by a leftover with the same bound). Its limit is sqrt(V). For each fixed k the block sum obeys the iid CLT; its centered difference from the full process at any N>=2^k has L² norm at most 2^(−k/2)/2 after normalization. Thus the characteristic functions converge to that of N(0,V), by first taking N to infinity then k to infinity. Centering with NF_q(a) instead of the exact finite mean costs at most 1/sqrt(N). Positivity: choose any dyadic lower truncation with a_k>0. Its rank is nonconstant at q in (0,1), and both the truncated rank and the leftover rank are increasing functions of independent site bits, so their covariance is nonnegative (condition in turn on each Bernoulli bit). Therefore V>=V_k>0. The same truncation argument and multivariate iid CLT give joint Gaussian limits at finitely many cutoffs.

At a=1/2, V=q²(1−q²)/2. At a=3/4, set u=2q−q²; the four-site block rank is B_1+B_2+U_1 U_2 for pair intersections B_i and pair unions U_i. Hence 4V=2q²(1−q²)+u²(1−u²)+4q²u(1−u). The positive last term would be missed by treating the two branches of the same pair as independent.

## Exact replay

The checker compares the mask recursion against direct F_2 elimination for every dyadic n up to 16, every mask, and every cutoff: 1,116,512 cases.

```js
function dim(N,t,mask){
 if(!t)return 0;if(t===N){let c=0;for(let x=mask;x;x&=x-1)c++;return c;}
 const h=N/2,a=mask&((1<<h)-1),b=mask>>h;
 return t<=h?dim(h,t,a&b):dim(h,h,a&b)+dim(h,t-h,a|b);
}
function rank(rows){
 const piv=Array(16).fill(0);let d=0;
 for(let x of rows)while(x){const i=31-Math.clz32(x);if(piv[i])x^=piv[i];else{piv[i]=x;d++;break;}}
 return d;
}
function brute(N,t,mask){const rows=[];for(let i=0;i<N;i++)if(!(mask>>i&1)){let v=0;for(let j=0;j<t;j++)if((j&i)===j)v|=1<<j;rows.push(v);}return t-rank(rows);}
let checks=0;
for(const N of [1,2,4,8,16])for(let mask=0;mask<(1<<N);mask++)for(let t=0;t<=N;t++){
 if(dim(N,t,mask)!==brute(N,t,mask))throw Error([N,t,mask]);checks++;
}
console.log(checks);
```
