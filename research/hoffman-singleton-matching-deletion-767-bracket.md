# An incidence deletion certifies spectral gap above 1.230

For the Hoffman–Singleton biaffine incidence graph, the [previous matching](https://github.com/eliottcassidy2000/math/blob/c5c50783baa38504f3a229d6d2f8ec9e17fab5c3/research/hoffman-singleton-nonaffine-matching-expansion.md) had nonconstant squared singular norm between 7.83 and 7.84. Alternating-cycle moves of that matching find a deletion whose squared norm lies strictly between 7.66 and 7.67, certified below. The resulting gap is >4−sqrt(7.67)>1.230.

In this factor, every cut with smaller shore size at least 13 crosses at least 14 edges, and every smaller shore of size at least 18 crosses at least 16. Indeed the spectral lower bound (4−sqrt(7.67))s(1−s/50) exceeds 12 at 13 and 14 at 18, is increasing through 25, and every boundary is even. This strengthens the cut margins but not the exact decoder budget. No optimality over matching deletions is claimed.

```js
function pd(p,U,V){
 const G=(i,j)=>{
  const x=i/5|0,y=i%5,u=j/5|0,v=j%5;let n=0;
  for(let m=0;m<5;m++)if(5*m+((y-m*x)%5+5)%5!==p[i]&&5*m+((v-m*u)%5+5)%5!==p[j]&&(y-v-m*(x-u))%5===0)n++;
  return n;
 };
 const B=Array.from({length:24},(_,i)=>Array.from({length:24},(_,j)=>BigInt(U*((i===j?1:0)+1)-V*(G(i,j)-G(i,24)-G(24,j)+G(24,24)))));
 let den=1n;
 for(let i=0;i<24;i++){
  const z=B[i][i];if(z<=0n){if(z===0n)throw Error("zero pivot");return false;}
  for(let j=i+1;j<24;j++)for(let k=i+1;k<24;k++){
   const w=z*B[j][k]-B[j][i]*B[i][k];
   if(w%den)throw Error("not exact");B[j][k]=w/den;
  }
  den=z;
 }
 return true;
}

const p=[15,11,7,13,24,0,22,6,3,20,19,9,16,14,18,23,17,2,21,4,12,1,8,10,5];
if(new Set(p).size!==25 || p.some((j,i)=>((i%5)-(i/5|0)*(j/5|0)-j%5)%5)) throw Error('matching');
if(!pd(p,767,100)||pd(p,766,100)) throw Error('bracket');
```
