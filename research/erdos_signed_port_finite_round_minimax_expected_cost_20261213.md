# Exact finite-round, zero-error marking budgets for hidden chains

In the [signed-leaf tree reconstruction model](https://github.com/eliottcassidy2000/math/blob/4a6aea924908bd19fb87056be4cb81c0e8292c76/research/tree_comparison_port_score_law_factorial_fibers_20261213.md), a known chain has r hidden names in unknown order between distinguishable anchors. Marking names in one batch reveals their order and the sets of names in the resulting gaps, but not their internal orders. This is exact access to the score law, not orientation sampling. Let T_q(r) be the smallest worst-case **expected** number of marks of any randomized, **zero-error** strategy with at most q rounds. The expected cost is not a hard deadline. Each round can make simultaneous queries in all current gaps.

The exact finite recurrence is
```
T_1(r) = max(r−1,0),   T_q(0) = T_q(1) = 0,
T_q(r) = min over 0≤k≤r of [ k + (k+1) E T_(q−1)(G) ]    (q≥2),
P(G=h) = binom(r−h−1,k−1) / binom(r,k), 0≤h≤r−k (k>0).
```
For k=0 there is one deterministic gap of size r. In particular T₂(r)=r−floor((r+1)²/4)/r for r≥1. This is exact, and stronger in its own model than just a fixed-success threshold. For an initial family of chains the mean costs add, without allocating extra rounds between chains.

## Proof

Under the uniform hidden permutation, every first batch of a given size k occupies a uniform k-subset of positions. Its k+1 gap sizes are a uniform weak composition of r−k, giving the displayed marginal. Conditional on the feedback each gap retains a uniform independent within-gap order. Giving all other gaps' orders for free cannot lower the required expected number of queries in a given gap below T_(q−1) of its size under this prior. More explicitly, condition on the outside orders and any random seeds: the projected decision rule in a fixed gap is an admissible possibly randomized rule under a uniform hidden order there. Conversely run optimal local strategies in parallel. At each round uniform choices of names by gap make the cost distribution the same on every hidden permutation. Thus the uniform-prior optimum equals the minimax expected optimum, inductively, and optimizing k gives the formula. If there is only one round, leaving two names would allow an indistinguishable swap whenever those names are adjacent; every input must be reconstructed exactly. Leaving only one always works.

With two rounds the last batch must mark all but one name in each nonempty first gap. The expected number left over is (k+1)P(G>0)=(k+1)(r−k)/r. Its maximum gives the closed two-round formula.

## Sharp limiting rates and a certified four-round bound

Write beta_q=lim_(r→∞)T_q(r)/r. For every fixed q this limit exists. The recurrence for q≥2 is
```
beta_q = inf over 0<x<1 of
          [x + x² sum_(h≥0) (1−x)^h T_(q−1)(h)],
          with endpoint values beta_(q−1) at x=0 and 1 at x=1 included.
```
If k/r→x in (0,1), the marginal G converges to Geom on {0,1,…} with mass x(1−x)^h. In fact its survival to h is binom(r−h,k)/binom(r,k)≤(1−k/r)^h. The geometric bound and T_(q−1)(h)≤h justify the expectation limit. If k/r→0, write T_(q−1)(h)=beta_(q−1) h+o(h) and sum over the k+1 gaps: the total error is ≤epsilon r+O_epsilon(k+1), so the limit is the previous rate. If k/r→1 the cost is between k and r. Compactness of the first-batch densities proves the recurrence and limit.

Thus beta₁=1 and beta₂=3/4. At three rounds the leftover fraction is the maximum of
```
[(1−x)(1+2x) + x² atanh(1−x)]/4.
```
For h≥1 the exact two-round leftover is h/4+1/2+1_(h odd)/(4h). Summing the last term uses the odd-power series of atanh. The maximizer is unique: the derivative of four times the expression is 1−4x+2x atanh(1−x)−x/(2−x), which starts at 1 and ends negative. Its own derivative decreases strictly from positive infinity to a negative number, as follows by one more differentiation. The maximizing first-mark density is about 0.33406284 and beta₃ is about **0.69986863**, in agreement with Euler's three-batch calculation.

At four rounds, the admissible choice x=1/4 already certifies **beta₄<0.681737**. Use the exact three-round dynamic program through gap size 60 and charge at most h on larger gaps. The tail after 60 is at most (3/4)^61[61/4+3/4]. The following code certifies the strict inequality using integers; it makes no claim that the trial x=1/4 is optimal. For reference, an initial chain of 27 names has expected costs about 26, 19.74074, 18.47328 and 18.01692 at rounds 1–4.

Finally beta_q decreases to **2/3**. The [unrestricted feedback optimum](https://github.com/eliottcassidy2000/math/blob/be9a50cbe1a7a69c04a295f770bd9da2b1905eb4/research/tree_signed_port_adaptive_minimax_budget_law_20261213.md) gives that lower bound. Conversely fix x>0, use the finite-round variational bound with first density x, and let q→∞. For every fixed h, enough rounds give the unrestricted optimum, which is at most 2h/3. Dominated convergence therefore bounds the limiting rate by x+(2/3)(1−x). Now let x tend to zero.

## Replay

```js
function solve(N,Q){
 const f=[Array.from({length:N+1},(_,r)=>Math.max(0,r-1))];
 for(let q=1;q<Q;q++){
   const g=[0];
   for(let r=1;r<=N;r++){
     let best=f[q-1][r];
     for(let k=1;k<=r;k++){
       let p=k/r,e=0;
       for(let l=0;l<=r-k;l++){e+=p*f[q-1][l];p*=(r-k-l)/(r-l-1);}
       best=Math.min(best,k+(k+1)*e);
     }
     g.push(best);
   }
   f.push(g);
 }
 return f;
}
const f=solve(240,4);
for(let r=1;r<=240;r++)if(Math.abs(f[1][r]-(r-Math.floor((r+1)**2/4)/r))>1e-10)throw Error(r);
const atanh=x=>Math.log((1+x)/(1-x))/2;
const slope=x=>1-4*x+2*x*atanh(1-x)-x/(2-x);
let a=0,b=1;
for(let t=0;t<50;t++){let x=(a+b)/2;if(slope(x)>0)a=x;else b=x;}
const x=(a+b)/2;
const beta=1-((1-x)*(1+2*x)+x*x*atanh(1-x))/4;

function certify4(){
 const N=60, C=[];
 for(let r=0;r<=N;r++){C[r]=Array(r+1).fill(1n);for(let k=1;k<r;k++)C[r][k]=C[r-1][k-1]+C[r-1][k];}
 const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
 let L=1n;for(let i=1n;i<=60n;i++)L=L*i/gcd(L,i);
 const T2=Array.from({length:N+1},(_,h)=>h===0?0n:BigInt(h)*L-BigInt(Math.floor((h+1)**2/4))*(L/BigInt(h)));
 const J=1000000000n, U=T2.map((v,r)=>{
  let num=v,den=L;
  for(let k=1;k<=r;k++){
   const d=L*C[r][k];
   let a=BigInt(k)*d, t=0n;
   for(let h=0;h<=r-k;h++)t+=C[r-h-1][k-1]*T2[h];
   a+=BigInt(k+1)*t;
   if(a*den<num*d){num=a;den=d;}
  }
  return (J*num+den-1n)/den;
 });
 const den=J*4n**62n;
 let num=den/4n+J*64n*3n**61n;
 for(let h=0;h<=N;h++)num+=U[h]*3n**BigInt(h)*4n**BigInt(N-h);
 if(num*1000000n>=681737n*den)throw Error("four-round upper certificate");
 return [num.toString(),den.toString()];
}
console.log({x,beta,n27:f.map(v=>v[27]),fourRoundCertificate:certify4()});
```
