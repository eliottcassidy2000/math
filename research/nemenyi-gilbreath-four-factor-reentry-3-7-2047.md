# First re-entry for all four-factor clocks with base 3, 7, 2047

For every d>1 coprime to 66, put q=2^d−1 and P=42987q. Every primitive binary trace XOR clock of periods (3,7,2047,q) first re-enters after width P at width 2P−1. Phases and primitive polynomials are arbitrary. This is a formal parity-clock result, not a consecutive-prime assertion.

## Moment transfer

Let M(t) be the quadratic window moment of the signed three-factor base of period Q=42987, total −1. Use the product of autocorrelation factors ((p+1)1_(p divides r)−1), so that for g the product of a subset of the periods and w its signed product of (p+1), the contribution to M(t) is w[g floor(t/g)^2+(2 floor(t/g)+1)(t mod g)]. Define V(t)=M(t)−t²/Q, a Q-periodic function. For the four-factor clock, grouping taps by residue modulo q gives
```
M4(L)=(q+1)[(q-b)M(a)+bM(a+1)]−M(L),   a=floor(L/q), b=L mod q.
E(L)=M4(L)−L(P−L+1).
```
The multiplier q preserves the base divisibility tests. The moment excess E is symmetric under L↔P−L. An intermediate width P+u passes iff all sums of length L=P−u are at most 1. If all S_L≤1, their total is L and each is at least −L; from (1−S_L)(S_L+L)≥0, E(L)≤0. Equality cannot pass for 2≤L≤P−2, since it forces every window sum to be −L or 1, both values occur by the mean, and adjacent windows differ by at most two. Width P+1 fails because there is a negative sign. Width P passes by total +1, and 2P−1 passes because its length-one complementary sum is at most 1.

## Finite base checks and uniform closure

Exact table:
```
min_(2≤t≤Q+1) [t(t+Q−1)−M(t)]         =0  (20 and 21)
min_(1≤t≤ceil(Q/2)) [Q M(t)+(Q−1)t²−Q²t] =42986
min_(1≤t≤ceil(Q/2)) [M(t)−t]              =42986
max_(0≤t<Q) Q V(t)                        =27598252870320
```
The short-window inequality extends to t≥2 by fixing t mod Q and increasing t in the quadratic t(t+Q−1)−t²/Q−V(t). Thus E(L)≥0 for 2≤L<q. For q≤L≤P/2 use y=L/q, u=b/q, A=1−1/Q, I=(1−u)M(a)+uM(a+1). The identity E=q²(I+A y²−Qy)+q(I−y)−V(L) gives E≥−max V: the first bracket is at least 3A/4 by chord error A u(1−u), the second is nonnegative.

The parity recurrence has degree D=d+16, and its recursion polynomial is nonzero at 1: the four primitive factors are distinct and none has root 1. So no run of D+1 all-negative signs exists. Then S_L≥−L+2 floor(L/(D+1)), and under the passing hypothesis the second-moment upper bound improves by 2 floor(L/(D+1))(P−L), by using the new lower endpoint in the same product inequality. For d≥13 and q≤L≤P−q the improvement is at least q(P−q)/(d+17) in either orientation, since 2 floor(z)≥z for z≥1 and L(P−L)≥q(P−q). At d=13 this lower bound exceeds 96 billion, whereas max V is below 643 million. The bound increases with d. This leaves only compatible d=5 and 7; the exact half-period scans for those have E minimum 0, at L=20,21. No full-period scan is needed for any later exponent.

The [CRT phase clock](../01-canon/theorems/THM-3364-cyclotomic-boolean-clocks-berggren-t4-xor-and-crt-phase.md) accounts for the product structure; [Weil's interpolation](./weil-gilbreath-infinite-four-factor-reentry-3-7-31.md) and [Cauchy's hard family](./cauchy-gilbreath-four-factor-reentry-complete-hard-base-and-two-families.md) supply the transfer and run-obstruction methods. Here the fixed basis includes the 2,047-state degree-11 trace.

## Exact reproduction

```js
const Q=42987,gs=[[1,1]];
for(const p of [3,7,2047]){let n=gs.length;for(let i=0;i<n;i++){let [d,w]=gs[i];gs[i]=[d,-w];gs.push([d*p,w*(p+1)]);}}
function m(t){let s=0;for(const [d,w] of gs){let a=Math.floor(t/d),b=t%d;s+=w*(d*a*a+(2*a+1)*b);}return s;}
const V=Float64Array.from({length:Q},(_,t)=>Q*m(t)-t*t),ms=Float64Array.from({length:Q},(_,t)=>m(t));
let short=Infinity, lim=Infinity, nonneg=Infinity,maxV=0,zeros=[];
for(let t=0;t<Q;t++)maxV=Math.max(maxV,V[t]);
for(let t=2;t<=Q+1;t++){const e=t*(t+Q-1)-m(t);short=Math.min(short,e);if(e===0)zeros.push(t);}
for(let t=1;t<=Math.ceil(Q/2);t++){lim=Math.min(lim,Q*ms[t]+(Q-1)*t*t-Q*Q*t);nonneg=Math.min(nonneg,ms[t]-t);}
const scan=[];
for(const d of [5,7]){
 const q=2**d-1,P=Q*q;
 let min=Infinity,z=[];
 for(let L=2;2*L<=P;L++){const a=Math.floor(L/q),b=L%q;
 const e=(q+1)*((q-b)*ms[a]+b*ms[a+1])-(L*L+V[L%Q])/Q-L*(P-L+1);
 if(e<min){min=e;z=[L];}else if(e===min)z.push(L);
 }
 scan.push({d,q,P,min,z});
}
return {Q,maxV,short,lim,nonneg,zeros,scan};
```
Run as a JavaScript function body. The finite calculations use only exactly representable integers (intermediates below 2^53), including the numerator divided by Q in the final two scans.
