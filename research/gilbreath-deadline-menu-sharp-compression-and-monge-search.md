# Deadline menu compression: sharp local constant and concave search

The [sparse deadline menu theorem](https://github.com/eliottcassidy2000/math/blob/e73337bf26ef264e99e4cd217b6c895ae9abd841/research/gilbreath-deadline-capacity-sparse-menu.md) used a per-gap bound δ²/8 and a quadratic-time dynamic program per menu size. The exact kernel improves both: **δ²/24** is the sharp small-gap constant against arbitrarily fine subdivision, and an exact ordered menu can be selected in **O(km log m)** real-arithmetic operations for k deadlines from m choices.

## Exact worst gap loss

For positive masses a<b, write δ=log(b/a), t=δ/2. Substitution in the secant formula gives the edge weight, independent of the absolute scale,
```
g(δ) = 2 sinh(t) exp(−t coth(t)).
```
The first edge from zero weighs 1. Subdividing [a,b], each fine-edge weight is at most the integral of exp(−f′(q)) over that fine interval, by Jensen with uniform q and f(q)=q log q. Refinement to mesh zero attains the integral in the limit. Its value is δ/e. Consequently the exact supremum of the logarithmic gap loss is
```
H(δ) = log(δ/(e g(δ))) = log(t/sinh(t)) + t coth(t) − 1.
```
Its derivative with respect to t is 1/t−t/sinh²(t). For 0<t<√3, coefficient comparison gives
```
sinh²(t) ≤ t²/(1−t²/3):
```
the coefficients of t² and t⁴ tie, and the ratio of successive positive coefficients on the left is 4/((2n+2)(2n+1))≤1/3. Hence the derivative is at most t/3 on this interval. For t≥√3 the bound follows already from 1/t≤t/3. Integrating proves H(δ)≤δ²/24. The derivative is t/3+O(t³) at zero, so H(δ)=δ²/24+O(δ⁴). Arbitrarily fine available masses in one coarse gap witness that this local quadratic constant cannot be improved.

The same log-bin construction as before therefore loses at most δ²/24 nats in total: sum the positive weights, with every coarse gap of log width at most δ compared against its own fine refinement. Cross-bin gaps with no omitted points and the first edge from zero have no loss.

## Monotone search and a matching dense-grid benchmark

The derivative of log g with respect to t is t/sinh²t. Its second derivative combined with the squared first derivative gives
```
g_tt/g = ((t coth t − 1)^2 − t²)/sinh² t < 0.
```
Indeed 0<t coth t−1<t, from tanh t<t and exp(2t)>1+2t. Thus g is strictly increasing and strictly concave on positive gaps. At fixed k≥2 a best unconstrained menu includes the extreme available masses: moving the first or last outward only increases its adjacent positive gap, while the first edge still weighs 1. Splitting strictly increases total weight, so use k choices whenever k≤m.

Set x_i=log q_i. For predecessors a<a' and destinations b<b' with a'<b, concavity yields the quadrangle inequality
```
g(x_b−x_a)+g(x_b'−x_a') ≥ g(x_b'−x_a)+g(x_b−x_a').
```
One way to see it is to compare the increment for moving left from a' to a at the shorter and longer gaps. Adding the previous-stage values preserves this inequality. Choosing the rightmost maximizing predecessor gives a nondecreasing sequence in b, so divide-and-conquer search in each DP row takes O(m log m) evaluations (linear scan length summed at each recursion level is O(m)). Infeasible indices remain outside the searched triangular range. This is exact in the same real-comparison model as the earlier DP, not a floating-point tie guarantee.

If all intermediate log masses in a span R are available, Jensen shows the best k-deadline menu spaces its k−1 positive gaps equally. Its capacity is log(1+(k−1)g(R/(k−1))), versus the fine-mesh limit log(1+R/e). For fixed R and k→∞ the gap is
```
R³ / [24(e+R)(k−1)²] + O_R((k−1)^−4).
```
The fixed-span rate is therefore attained as well as bounded. This is about optimizing the support of a prior in the nested deadline channel, not preserving every prior or controlling prime gaps.

## Numerical replay
The analytic proofs above are exact; this script only checks the algorithm against the quadratic recurrence and samples the envelope.

```js
function g(x){if(!x)return 0;const t=x/2;return 2*Math.sinh(t)*Math.exp(-t/Math.tanh(t));}
function step(x,prev,j,fast){
 const m=x.length,A=Array(m).fill(-Infinity);
 function put(b,l,h){let at=l;for(let a=l;a<=Math.min(h,b-1);a++){
   const val=prev[a]+g(x[b]-x[a]);if(val>=A[b]){A[b]=val;at=a;}}return at;}
 function run(l,h,a,b){if(l>h)return;const m=(l+h)>>1,v=put(m,a,b);run(l,m-1,a,v);run(m+1,h,v,b);}
 if(fast)run(j,m-1,j-1,m-2);else for(let b=j;b<m;b++)put(b,j-1,b-1);
 return A;
}
function compare(x){
 let a=Array(x.length).fill(-Infinity),b=a.slice();a[0]=b[0]=1;
 for(let j=1;j<x.length;j++){a=step(x,a,j,false);b=step(x,b,j,true);
  if(a.some((v,i)=>v!==b[i]&&Math.abs(v-b[i])>1e-12))throw Error([x,j,a,b]);}
}
let seed=9647;for(let i=0;i<240;i++){let x=[0];for(let j=0;j<3+i%24;j++){seed=(seed*48271)%2147483647;x.push(x.at(-1)+seed/2147483647+0.0001);}compare(x);}
for(let i=1;i<=1000;i++){const x=i/100,t=x/2,loss=Math.log(x/(Math.E*g(x)));
 if(loss<-1e-12||loss>x*x/24+1e-12)throw Error([x,loss]);}

```
