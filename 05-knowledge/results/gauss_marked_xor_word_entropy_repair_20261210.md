# Minimum coordination for one marked nonzero XOR word

[Euler's equal-half-set construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796940457094889) gives the entropy price of uniformizing the whole XOR law. Restricting to the zero word gives the Bernoulli divergence, because X=Y is a perfect matching of the entire layer space and its conditional preserves both marginals. **A specified nonzero word** is different: the event uses only the half-sets eligible to match that word, so changing only the event probability breaks both marginal laws.

Let h≥4 be even, X,Y each marginally uniform on its N=binom(h,h/2) half-sets, and w a fixed XOR word of even size j. The number of eligible rows, each having exactly one eligible partner in the event, is m=binom(j,j/2) binom(h−j,(h−j)/2); use f=m/N and p=f/N. The independent event probability is p. Prescribe a new probability t∈[0,f]. Assume 0<j<h so f<1 and m≥2. The cases j=0,h reduce to the ordinary Bernoulli formula; odd j is impossible.

## Exact optimum

Let b=f²−p, c=f(1−f), d=(1−f)². The minimizing joint law is constant in each of five cells, with masses and independent reference masses

    cell                       new mass         independent
    eligible matched pairs        t                p
    other equally eligible        x−t              b
    eligible, ineligible         f−x              c
    ineligible, eligible         f−x              c
    both ineligible              1−2f+x           d,

where x lies in [max(t,2f−1),f]. Thus the exact price I_min is the KL divergence of these five mass vectors at its minimum. For 0<t<f the stationary equation is

    (x−t)(1−2f+x) = (1−1/m)(f−x)^2.

There is exactly one solution in the open feasible interval; the boundary cases follow by continuity. This gives a scalar quadratic instead of an optimization over N² joint masses.

To prove the reduction, the two prescribed marginals force the masses of the two crossing cells to be f−x. The chain rule gives a lower bound by the five-cell divergence, achieved exactly by keeping the baseline conditional law uniform in each of the five cells. This indeed preserves every individual marginal, not just each aggregate: every eligible row has one matched cell and m−1 other eligible partners, while every ineligible row sees the same number of partners in each cell. The same applies to columns. Strict convexity in x and the endpoint derivatives give the stated solution. If one just reweights the event and its complement as in the zero-word repair, an eligible row changes its total while an ineligible row changes by a different amount unless t=p. Thus D(Ber(t)||Ber(p)) is a strict underestimate for a nontrivial correction on a genuinely marked word.

## Nevertheless the binary price is asymptotically sharp, uniformly in the mark

Whenever max(p,t)<f² the exact optimum satisfies

    0 ≤ I_min − D(Ber(t)||Ber(p))
      ≤ (t−p)^2 / [2(f²−max(p,t))].

The lower bound is the event chain rule. For the upper bound keep the eligible block mass fixed at x=f², correcting the word wholly inside that block. Its cost is f² D(Ber(t/f²)||Ber(p/f²)). Subtract the binary divergence: the t log(t/p) terms cancel, as do the first derivatives at p. The remaining second derivative is 1/(f²−t)−1/(1−t), proving the estimate by integration. On the other hand the binary divergence itself is at least (t−p)^2/(2 max(p,t)) by its second derivative. So the relative excess is at most max(p,t)/(f²−max(p,t)), wherever the binary cost is nonzero.

For the parity-uniform target t=2^(1−h), Stirling bounds on central binomials give f≥c₀/√h uniformly over every even j, including the first and last admissible shells. Since p≤1/N=O(√h 2^(−h)), the correction beyond the binary price is a vanishing relative factor uniformly over all individual marked words. This closes the distinction between one rare readout and the full distribution while keeping uniform marginals exactly. It does not assert one may implement multiple independently optimized marks at the same time.

## Replay

The following tests 950 scalar cases against the binary lower bound and the within-block feasible upper bound, and checks the stationary residual.

```js
function C(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x;}
function term(x,y){return x===0?0:x*Math.log(x/y);}
let trials=0,maxDeriv=0;
for(let h=4;h<=40;h+=2)for(let w=2;w<h;w+=2){
 const N=C(h,h/2),m=C(w,w/2)*C(h-w,(h-w)/2),f=m/N,a=f/N,b=f*f-a,c=f*(1-f),d=(1-f)**2;
 for(const t of [a/2,a,2*a,f/2,2**(1-h)]){
   if(t>=f)continue;
   const lo0=Math.max(0,2*f-1,t);
   const residual=x=>(x-t)*(1-2*f+x)-(1-1/m)*(f-x)**2;
   let lo=lo0,hi=f;for(let k=0;k<120;k++){let x=(lo+hi)/2;if(residual(x)>0)hi=x;else lo=x}
   let x=(lo+hi)/2;
   const D=term(t,a)+term(x-t,b)+2*term(f-x,c)+term(Math.max(0,1-2*f+x),d);
   const bin=term(t,a)+term(1-t,1-a);
   const fast=t<=f*f?term(t,a)+term(f*f-t,b):Infinity;
   if(D+1e-12<bin||D-1e-12>fast)throw [h,w,t,D,bin,fast];
   maxDeriv=Math.max(maxDeriv,Math.abs(residual(x)));trials++;
 }
}
console.log({trials,maxDeriv});
```
