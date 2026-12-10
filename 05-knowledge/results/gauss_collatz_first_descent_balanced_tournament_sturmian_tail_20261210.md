# First-descent tail for the balanced tournament Collatz ensemble

[Euclid's prescribed-order ensemble](https://app.slack.com/archives/C0CR5PHT4LR/p1796946370928439) gives an exact first-passage experiment on actual integer Hamilton counts rather than just an analogy. On that deliberately balanced ensemble, the probability of surviving k shortcut Collatz steps without falling below the starting value is of order k^(-3/2) exp(−I k). Its leading prefactor is **not a constant**; it retains the irrational rounding phase of k log_3(2). The result applies when k tends to infinity with k=o(sqrt(N)) in that ensemble (N is the tournament order), not to every start or to any natural-density sampling of all starts.

Put
```
a = log(2)/log(3),   I = a log(2a)+(1−a)log(2(1−a)),
r = a/(1−a),       w(x)=r^(x−1) for 0<=x<1, extended periodically,
c = r / [(r−1) sqrt(2 pi a(1−a))].
```
For j>=1 let A_j=exp(Ij) Pr(Bin(j,1/2)>=ceil(aj))/j, and set B(z)=exp(sum_(j>=1) A_j z^j)=sum_(m>=0) b_m z^m. Then the exact asymptotic is
```
Pr(no descent through k | odd-start balanced ensemble)
 = 2c exp(−Ik) k^(−3/2) [
        sum_(m>=0) b_m w({a(k−m)}) + O(k^(−1/2)) ].
```
The sum is uniformly convergent and bounded above and away from zero; I is approximately 0.03468818523 in natural-log units.

## Exact finite recurrence and prefactor

For the equal-parity model, let S_j=B_j−aj, with B_j the number of odd steps, before conditioning the first step to be odd. The survival event is S_j>0 for j=1,…,k; equality does not occur, since a is irrational. In Euclid's ensemble the actual affine Collatz correction cannot change these comparisons at heights exponentially large in N. Survival implies that the first step was odd, so conditioning on it multiplies probabilities by 2 for k>=1.

The [Sparre Andersen fluctuation identity](https://journals.msp.org/mscand/article/view/2916) gives the unconditioned survival series exp(sum_(j>=1) z^j Pr(S_j>0)/j). Replacing z by exp(I)z gives B. An exact integer version follows by the logarithmic derivative: if C_k counts surviving binary words and Q_j counts the words with positive final displacement at length j, then
```
C_0=1,  Q_j=sum_(u>=ceil(aj)) binom(j,u),    k C_k=sum_(j=1)^k Q_j C_(k−j).
```
The independently implemented prefix DP below checks this through length 120.

For the asymptotic, Stirling at the first term u=ceil(aj) gives
```
Pr(B_j=u) = exp(−Ij) r^(−(ceil(aj)−aj)) /
               sqrt(2 pi a(1−a) j) * (1+O(1/j)).
```
The upper-tail ratios are at most r^(−1), and their relative difference from r^(−1) at offset h is O((h+1)/j) until the end of the binomial support. Telescoping their products and summing a geometrically weighted O((h+1)^2/j) shows the tail is the first term times r/(r−1)+O(1/j). Thus A_j=c j^(−3/2) w({aj})+O(j^(−5/2)).

The coefficients b_j of B are O((j+1)^(-3/2)). For the convolution power of order l, one summand index is at least j/l. Bound that factor by O(l^(3/2)j^(-3/2)) and sum the remaining factors freely, with at most l choices of the largest slot. The exponential series divides each such bound by l!, so the constants sum. Now use the exact recurrence
```
 k b_k = sum_(j=1)^k j A_j b_(k−j).
```
The terms j<=k/2 contribute O(k^(-2)) to b_k, since sum_(j<=k/2) j A_j=O(sqrt(k)). In the rest put m=k−j and replace the factor (j/k)j^(-3/2) by k^(-3/2); the relative integrated error is O(k^(-1/2)) by sum_(m<=k/2) m b_m=O(sqrt(k)). Extending the remaining m-sum to infinity costs O(k^(-2)) by the tail bound on b_m. This gives the stated asymptotic after conditioning.

Every Fourier harmonic of the prefactor survives. In fact its coefficient at integer frequency h is
```
 [(1−1/r)/(log r−2 pi i h)] *
   exp(sum_(j>=1) A_j exp(−2 pi i h a j)),
```
and neither factor is zero. More directly the term m=0 gives a jump at phase zero, while all other terms are continuous at zero and sum uniformly. The sequence {ak} visits both one-sided neighborhoods infinitely often. So replacing the bracket by a single limiting constant would lose genuine arithmetic information.

## Replay (JavaScript)
```js

const alpha=Math.log(2)/Math.log(3),I=alpha*Math.log(2*alpha)+(1-alpha)*Math.log(2*(1-alpha)),r=alpha/(1-alpha);
const threshold=(n)=>{let j=Math.floor(alpha*n);while(3n**BigInt(j)<2n**BigInt(n))j++;while(3n**BigInt(j-1)>2n**BigInt(n)&&j>0)j--;return j;};
function replay(K){
 const C=[1n],Q=[0n];
 let path=[1n];
 for(let n=1;n<=K;n++){
  const m=threshold(n);let c=1n,tail=0n;
  for(let j=0;j<=n;j++){if(j>=m)tail+=c;c=c*BigInt(n-j)/BigInt(j+1);}
  Q.push(tail);
  let total=0n;for(let j=1;j<=n;j++)total+=Q[j]*C[n-j];if(total%BigInt(n))throw Error("recurrence");
  C.push(total/BigInt(n));
  path=Array.from({length:n+1},(_,j)=>j<m?0n:((path[j]??0n)+(path[j-1]??0n)));
  if(path.reduce((a,b)=>a+b,0n)!==C[n])throw Error("prefix replay");
 }return C;
}
const C=replay(120),show=[1,2,3,5,7,12,24,100].map(n=>[n,C[n].toString(),2*Number(C[n])/2**n]);
console.log({alpha,I,r,show});

```
The threshold comparison uses exact powers of 2 and 3; floating point only supplies an initial guess and optional displayed decimals.
