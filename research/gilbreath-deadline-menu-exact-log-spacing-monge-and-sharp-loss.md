# The exact deadline menu is log-spaced: Monge optimization and a sharp loss bound

[Euler's sparse deadline menu](https://github.com/eliottcassidy2000/math/blob/e73337bf26ef264e99e4cd217b6c895ae9abd841/research/gilbreath-deadline-capacity-sparse-menu.md) reduces selection to a weighted path and proves a quadratic compression guarantee. The weight is a strictly concave function of just **one log gap**. This gives the exact continuous optimum, a faster discrete algorithm and the sharp uniform small-gap constant.

## Evaluate one edge

Write x_i=log q_i. For positive endpoints q_a<q_b, set g=x_b−x_a and t=g/2. Its contribution to exponentiated capacity is
```
 W(g) = (1−exp(−g)) exp(−g/(exp(g)−1))
      = 2 sinh(t) exp(−t coth(t)).
```
The edge from zero contributes one regardless of the first retained mass. For g>0, W is strictly increasing and strictly concave: the derivative of log W with respect to t is t csch²(t), and the sign of the second derivative of W is that of
```
1−2t coth(t)+t² csch²(t).
```
Multiplying this expression by sinh²(t) gives sinh²(t)−2t sinh(t) cosh(t)+t². It starts at zero and its derivative is −4t sinh²(t)<0. Extend W continuously with W(0)=0.

## Optimal continuous and discrete menus

Let L=log(q_max/q_min)>0 and k≥2. An optimum uses both endpoints and all k distinct masses if they are available: extending an endpoint increases the incident gap and splitting an edge strictly increases its total weight by concavity and W(0)=0. When all masses between the endpoints are allowed, Jensen now proves the unique optimum is **equal log spacing**, with
```
 C_k = log(1+(k−1) W(L/(k−1))).
```
Thus the optimal finite menu on the continuous interval is a literal geometric progression of the masses. Taking k large at fixed L gives
```
 log(1+L/e)−C_k = L³ / (24(e+L)(k−1)²) + O_L(k^(-4)).
```
Use W(g)=(g/e)(1−g²/24+O(g⁴)), by the expansion of sinh and coth. This gives the exact coefficient in the continuous small-error budget.

For an arbitrary list of m available masses, Euler's path recurrence is anti-Monge. With a<b<c<d in log mass order, the two differences c−a,d−b are more balanced than d−a,c−b with the same sum. Concavity gives
```
 W(c−a)+W(d−b) ≥ W(d−a)+W(c−b).
```
Equivalently the advantage of using the later predecessor is nondecreasing with the destination, as long as both predecessors are legal. Adding the previous-row DP values preserves it. The smallest maximizing predecessor can therefore be chosen nondecreasing across the destinations. A divide-and-conquer maximum search on each row (search the middle destination, then restrict the two halves' predecessor ranges using its argmax) takes O(m log m) comparisons and evaluations per row. The resulting bound is O(k m log m) real operations, with backtracking for the menu, instead of the full quadratic scan. This is not a claim that rounded floating-point comparisons are exact.

## Sharp uniform small-gap loss

In an interval of log length g, a fully refined menu can contribute no more than g/e, either by Jensen as in the earlier capacity bound or by W(g)≤g/e applied to every subdivision. Define the logarithmic contribution loss
```
 psi(t)=log((g/e)/W(g)) = t coth(t)−1−log(sinh(t)/t).
```
Then psi'(t)=1/t−t/sinh²(t)≤t/3. For t≥sqrt(3) this is immediate. For t<sqrt(3), the coefficients in (sinh(t)/t)² start at 1 and their successive ratios are 4/((2n+3)(2n+4))≤1/3. Hence the square is at most 1/(1−t²/3), implying the derivative inequality. Integration gives psi(t)≤t²/6=g²/24.

Therefore, if all coarsened gaps have log length at most δ, the capacity loss is at most **δ²/24 nats**, improving the earlier δ²/8. Uncoarsened edges and the unit from the zero edge cause no loss. The constant is sharp uniformly in the log range: take arbitrarily many equal coarse gaps δ and refine each densely. As the log range grows, the unit first edge has negligible relative weight, so the loss approaches psi(δ/2)=δ²/24+O(δ⁴). At fixed log range the continuous coefficient above accounts for the first edge instead of discarding it.

## Numerical controls for the algorithms (not used in the proof)

```js
function w(g){if(!g)return 0;return -Math.expm1(-g)*Math.exp(-g/Math.expm1(g));}
function slow(x,k){
 let f=x.map((_,i)=>i===0?0:-Infinity);
 for(let a=1;a<k;a++)f=x.map((v,j)=>j<a?-Infinity:Math.max(...f.slice(0,j).map((u,i)=>u+w(v-x[i]))));
 return f.at(-1);
}
function fast(x,k){
 let f=x.map((_,i)=>i===0?0:-Infinity);
 for(let a=1;a<k;a++){
  const g=x.map(()=>-Infinity);
  function run(lo,hi,u,v){
   if(lo>hi)return;const j=(lo+hi)>>1;let at=u;
   for(let i=u;i<=Math.min(v,j-1);i++){const z=f[i]+w(x[j]-x[i]);if(z>g[j]){g[j]=z;at=i;}}
   run(lo,j-1,u,at);run(j+1,hi,at,v);
  }
  run(a,x.length-1,a-1,x.length-2);f=g;
 }return f.at(-1);
}
let seed=51;const rnd=()=> (seed=(Math.imul(1664525,seed)+1013904223)>>>0)/2**32;
for(let t=0;t<800;t++){
 const n=2+Math.floor(35*rnd()),k=2+Math.floor((n-1)*rnd()),x=[0];
 while(x.length<n)x.push(x.at(-1)+.01+3*rnd());
 if(Math.abs(slow(x,k)-fast(x,k))>1e-9)throw Error("DP");
 for(let i=0;i<4;i++){
  const q=.00002+8*rnd();
  if(Math.log(q/Math.E/w(q))>q*q/24+1e-10)throw Error("loss");
 }
}
```

This selects near-optimal synthetic deadline channels; it preserves neither an arbitrary fixed prior nor a law for actual prime-gap heights.
