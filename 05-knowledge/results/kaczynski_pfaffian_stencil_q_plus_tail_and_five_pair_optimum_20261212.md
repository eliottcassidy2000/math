# One shared chart glues a whole tail: the five-pair optimum is ten

Extend [Hadamard's optimal seven-chart four-pair stencil](https://github.com/eliottcassidy2000/math/blob/4ed07b788b6b1ed1f3538c78eb0f97aca9b1281e/05-knowledge/results/hadamard_seven_chart_glued_pfaffian_stencil_20261212.md) in the multiaffine pair-parameter interpolation model. Over an even field F_q, for q−1+r variables with 1≤r≤q−2 there is a nested bank of
```
(q−1)(r+1)+1
```
charts that recovers the top coefficient at every prefix. Over F4 this gives **exactly ten** charts for five pair parameters, improving the 7×2 tensor construction. The lower bound is for this interpolation model, not for arbitrary physical probes outside the model.

## Glue r+1 lines by one evaluation

Split the coordinates into q−1 head variables y and r tail variables. Choose distinct tail diagonal parameters t_0,...,t_r and c outside them. Let P(T)=product_i(T−t_i), w_i=1/P'(t_i), and let a_i be a direction in the head with all entries nonzero, of product D_i=(c−t_i)/P(c). Keep the q−1 nonzero points (z a_i, t_i,...,t_i) on each line, and the single extra chart (0,c,...,c).

Summing all q points of line i gives D_i times the top head coefficient on that tail. To extract the top tail coefficient use weights w_i on those head coefficients, hence weights
```
A_i=w_i/D_i = P(c)/[(c−t_i) P'(t_i)]
```
on the chart values. But the right-hand side is exactly the Lagrange evaluation coefficient at c. The missing q-zero-point reads therefore glue to the *single* extra chart with weight 1, since the polynomial at y=0 restricts to a degree≤r polynomial on the tail diagonal. This proves the top-coefficient identity.

For an earlier prefix with r0≤r tail variables, use any r0+1 of the same lines. If their node polynomial is P0, the line weight w_i^(0)/D_i is P(c)/P0(c) times the Lagrange evaluation coefficient for that subset. Thus the same shared chart still replaces all omitted zero points, just with weight P(c)/P0(c). Head-only prefixes use one projected line and the projected shared zero point. This is actual prefix compatibility, not a new interpolator chosen after seeing values.

## Ten is necessary for five over F4

Write N_d for the minimum chart count, allowing adaptive deterministic evaluation as in Hadamard's zero-transcript reduction. For a bank of N points, some field value in any fixed coordinate occurs at least ceil(N/q) times. Restrict to polynomials divisible by the monic linear factor vanishing at that value; then the remaining evaluations must still recover a top coefficient in d−1 variables. Thus
```
N − ceil(N/q) ≥ N_(d−1).
```
For q=4 and d=5, N_4=7, ruling out N≤9. The construction above with r=2 gives 10. The replay verifies every monomial of every one of the five prefixes.

```js

const M=(a,b)=>((b&1)?a:0)^((b&2)?[0,2,3,1][a]:0);
const I=[0,1,3,2],t=[0,1,2],c=3;
const prod=a=>a.reduce(M,1),P=prod(t.map(x=>x^c)),D=t.map(x=>M(x^c,I[P]));
const chart=t.flatMap((x,i)=>[1,2,3].map(z=>[M(z,D[i]),z,z,x,x]));chart.push([0,0,0,c,c]);
const ev=(x,m,k)=>prod(x.slice(0,k).filter((_,i)=>m>>i&1));
for(let k=1;k<=5;k++){
 const weights=Array(10).fill(0);
 if(k<=3){
  const s=[0,1,2,3].slice(0,k+1);
  for(const x of s){const w=I[prod(s.filter(y=>y!==x).map(y=>x^y))];
   weights[x?x-1:9]=M(w,I[D[0]]);
  }
 }else{
  const s=t.slice(0,k-2),R=prod(s.map(x=>x^c));
  s.forEach((x,i)=>{const w=I[prod(s.filter(y=>x!==y).map(y=>x^y))];for(let j=0;j<3;j++)weights[3*i+j]=M(w,I[D[i]]);});
  weights[9]=M(P,I[R]);
 }
 for(let m=0;m<1<<k;m++){
  let u=0;chart.forEach((x,i)=>u^=M(weights[i],ev(x,m,k)));
  if(u!==(+(m===(1<<k)-1)))throw Error([k,m,u]);
 }
}
console.log('ten charts recover all five prefixes');
```
