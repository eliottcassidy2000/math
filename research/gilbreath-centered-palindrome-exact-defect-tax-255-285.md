# Exact defect tax for forcing zero-centered palindromes on wheels 255 and 285

Use the [exact min-plus recurrence](https://github.com/eliottcassidy2000/each-problem/blob/903d26782bc6081afdd1456791a58884175d6f55/gilbreath/sharp-tent-exact-defect-laws-255-and-285.md) for unit-scale tents. Compare the original unrestricted optimum with the optimum when the gap word must be a palindrome and reflected labels must sum to zero modulo the wheel. Requiring this symmetry leaves the growth rate unchanged, but can cost **six additional composite labels**, not just the one suggested by the parity of the defect count.

For the successive extra costs 0 through 6, the exact tallies among one full eventual period are:
```
wheel 255 (period 255): 106,21,64,17,43,3,1
wheel 285 (period 570): 224,73,153,57,60,2,1
```
At q=100000 the centered palindrome minima are 2 on wheel 255 and 352 on wheel 285, versus unrestricted 2 and 351. On wheel 285 the **last** width with at most K defects in a centered palindrome is 565+570 floor(K/2), for every K≥0. In particular, giving the palindrome one extra missed label never buys a larger width; the unrestricted tent can use that extra allowance.

In the notation of the source recurrence, a half has central gap v and right endpoint t. For the reflected labels to be negatives, its two endpoints t−2v,t must sum to zero, hence t=v because the wheel is odd. For a palindromic completion there is no need to join two different states: reflect the very same half. Each half's bad labels are doubled, except both shared central labels, so the exact cost is min_v(2F(v,v)−2I(v)). This takes only the diagonal of the full state, and propagates under the same witnessed frontier repeats as the unrestricted score. The finite replay checks the last-width law up to the start of the repeat and one full translated window; both defect minima advance by two per step 570 thereafter. No assertion is made for other centers, arbitrary scales, or prime occurrence.

```js

function minplus(ps,L){
 const P=ps.reduce((a,b)=>a*b,1),S=P*P,mod=x=>(x%P+P)%P;
 const I=Uint8Array.from({length:P},(_,t)=>+ps.some(p=>t%p===0));let F=new Int16Array(S),G=F.slice(),V=[],Q=[];
 for(let v=0;v<P;v++)for(let t=0;t<P;t++)F[v*P+t]=I[t]+I[mod(t-2*v)]+I[mod(t-4*v)];
 for(let q=0;q<=L;q++){
  let best=2*q+4, sym=best;for(let v=0;v<P;v++)sym=Math.min(sym,2*F[v*P+v]-2*I[v]);
  for(let v=0;v<P;v++){const v0=v*P,y0=mod(-v)*P;let l=mod(-2*v);for(let t=0;t<P;t++){let f=F[v0+t]+F[y0+l]-I[t]-I[l];if(f<best)best=f;l++;if(l===P)l=0;}}
  V.push([best,sym]);
  if(q%P===0){for(const [t,Z] of Q){const d=F[0]-Z[0];if(F.every((f,i)=>f-Z[i]===d))return {q,t,d,V};}Q.push([q,F.slice()]);}
  let h=(q+1)%P;
  for(let v=0;v<P;v++){const a=mod(v-h)*P,b=mod(v+h)*P,v0=v*P;let l=mod(-2*v);for(let t=0;t<P;t++){G[v0+t]=Math.min(F[a+l],F[b+l])+I[t];l++;if(l===P)l=0;}}
  [F,G]=[G,F];
 }return {V};
}


for(const [ps,L,want,T,step] of [
 [[3,5,17],765,[106,21,64,17,43,3,1],510,255],
 [[3,5,19],1710,[224,73,153,57,60,2,1],1140,570]
]){
 const z=minplus(ps,L);if(z.t!==T||z.q-T!==step)throw Error("frontier");
 const f=(q,i)=>q<T?z.V[q][i]:z.V[T+(q-T)%step][i]+2*z.d*Math.floor((q-T)/step);
 const H=Array(7).fill(0);for(let q=T;q<L;q++)H[f(q,1)-f(q,0)]++;
 if(H.join()!==want.join())throw Error("palindrome tax");
 if(step===570)for(let k=0;k<=7;k++){
   let last=-1;for(let q=0;q<=L+7*step;q++)if(f(q,1)<=k)last=q;
   if(last!==565+570*Math.floor(k/2))throw Error("budget");
 }
 console.log(ps,H,f(100000,1));
}
```
