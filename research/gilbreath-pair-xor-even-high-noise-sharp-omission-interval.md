# Sharp high-noise interval for even pair-XOR banks

Extend the [maximal-lie rule](https://github.com/eliottcassidy2000/math/blob/65e29bb4584d2992c8877c031c85563df6d16b5d/research/riemann-gilbreath-pair-xor-even-order-maximal-lies.md) and the [two balanced high-noise cases](https://github.com/eliottcassidy2000/math/blob/3ed44e5aaffc1b284dd2486252c746ca3c24cdf7/research/gilbreath-pair-xor-balanced-even-top-two-fault-budgets.md). Let the mask shores have positive even sizes a≤b and total N. The smallest relevant cut in the complete bank has size 2(N−2). Ask for cut distance k=2(N−2)−t, which corrects e lies and j flagged erasures when k≥2e+j+1. Each pair may be queried only once. Then the sharp budget is
```
binom(N,2) − bt/2,    0 ≤ t ≤ min(b−1, N−2 floor(N/4)−2).
```
One can always omit an arbitrary t-regular graph on the larger shore and keep all other pairs. Each additional tolerated loss of a unit of cut distance lets this bank drop exactly b/2 more pairs throughout the interval.

## Upper bound on omissions
Let H be the omission graph and let α,β be its maximum degrees on the two shores. A mixed pair {x,y} must lose at most t edges from its cut. Its loss is d_H(x)+d_H(y)−2H_xy. In particular α+β≤t+2. The **minus sign** matters: a missing cross edge makes its own two-site cut easier to pass.

If b≥a+2, a fixed degree-α vertex in the small shore makes at most α exceptions on the large one to the bound t−α on degree; those exceptions are bounded by t−α+2. Summing degrees gives
```
2|H| ≤ aα+b(t−α)+2α ≤ bt.
```
If b≥a+4, equality forces α=0 and hence a t-regular omission graph on the larger shore. The same argument still proves the numerical bound when b=a+2.

If a=b=s, the stated range has t≤s−2. When α+β≤t the bound is immediate. If α+β=t+1, all vertices attaining α must be adjacent to all vertices attaining β. There are at most β of the former and at most α of the latter. Consequently the total degree is at most s(t−1)+α+β≤st. If α+β=t+2, all vertices with degree at least α−1 on the first shore must be adjacent to a fixed vertex of degree β, so there are at most β such vertices. The analogous bound on the other shore is α. Starting from degree ceilings α−2 and β−2, each of these exceptions adds at most two, which makes the total degree at most s(t−2)+2(t+2)≤st. This completes the upper bound without assuming the omitted edges stay on one shore.

## Attainment
A t-regular graph exists on b even vertices: take cyclic neighbors at distances 1 through floor(t/2), and the antipodal matching if t is odd. For any relevant cut use its smaller side of size q; q is even, 2≤q≤2 floor(N/4), and at least one of its vertices is outside the omission shore. Thus at most t(q−1) omitted edges cross. The original full cut had size q(N−q), and
```
q(N−q)−t(q−1) − [2(N−2)−t] = (q−2)(N−q−2−t) ≥ 0.
```
The bank is valid. More generally for equal shores any two internal regular omission graphs whose degrees add to t also attain the bound: each shore contributes at most its degree times q−1. This does not classify all optimizers at the narrow balance boundaries.

Exact replay: 154 constructions and 1,638,458 relevant-cut checks through N=18. The regime between this theorem and the [low-noise formula](https://github.com/eliottcassidy2000/math/blob/154449c665c8bbfffc25874015836fa2d24021fe/research/gilbreath-pair-xor-arbitrary-lies-exact-odd-order.md) is not covered in general. The result is an information budget, not a statement about prime realization.

```js
console.log((()=>{
let instances=0,cuts=0;
for(let N=4;N<=18;N+=2)for(let a=2;a<=N/2;a+=2){
 const b=N-a;for(let t=0;t<=Math.min(b-1,N-2*Math.floor(N/4)-2);t++)
 for(let x=0;x<=t;x++){
 if(a<b&&x>0||x>=a||t-x>=b)continue;
 let H=[];for(let [start,n,d] of [[0,a,x],[a,b,t-x]])for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
 if(Math.min(j-i,n+i-j)<=Math.floor(d/2)||(d%2&&j-i===n/2))H.push([i+start,j+start]);
 const pop=(s)=>{let k=0;while(s){s&=s-1;k++}return k};
 for(let S=0;S<1<<(N-1);S++){let u=pop(S&((1<<a)-1)),v=pop(S>>a);if(!(u%2&&v%2))continue;
 let z=u+v,h=H.filter(([i,j])=>((S>>i)^(S>>j))&1).length;
 if(z*(N-z)-h<2*(N-2)-t)throw Error("cut");cuts++}
 if(2*H.length!==b*t)throw Error("count");instances++;
}}
return {instances,cuts};
})())
```
