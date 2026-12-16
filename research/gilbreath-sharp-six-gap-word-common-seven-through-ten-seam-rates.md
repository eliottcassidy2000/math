# The six-gap extremizer loses its extremality once runs may reach seven through ten

The [sharp rate 4/23 for runs of at most six gaps](https://github.com/eliottcassidy2000/math/blob/4de22e2f2321097f0221a0422760f81a5eed9426/research/gilbreath-six-gap-shared-seams-sharp-four-per-twenty-three.md) supplies this periodic ternary word:
  2121122121122121212121212112212112212122121211
of length 46, repeated. Here is the exact rate on finite prefixes when one keeps **common seam locations** at both 5 and 7 and varies the run cap:

| Clean-run cap in gaps | Exact limiting repairs per difference on this word | Exact period of a repeated normalized DP state (a certified period, not necessarily least) |
|---:|---:|---:|
| 6 | 4/23 | 46, with 8 repairs |
| 7 | 87/598 | 598, with 87 repairs |
| 8 | 3/23 | 46, with 6 repairs |
| 9 | 13/115 | 230, with 26 repairs |
| 10 | 19/184 | 184, with 19 repairs |
| No cap, only prime 5 | 2/23 | 46, with 4 repairs |
| No cap, primes 5 and 7 only | 2/23 | 46, with 4 repairs |

For each cap 6 through 10 the result holds for **all prime wheels** on this particular word (more precisely, for repairs constrained to have that clean-run cap). The lower bound works already at primes 5 and 7. The upper bound uses the same cuts and both chosen entering/ending phases at 5,7; at every prime ≥11 a run of at most ten new vertices excludes at most ten possible starting gaps. Hence at least one gap remains regardless of the entering nonzero phase. Use CRT for finitely many places up to the word length, and choose the signed defect at each seam in its CRT class with the required positive magnitude. An upward common shift of all half-gaps by the wheel ensures positivity without changing the differences. Prime 3 fixes the sign word and prime 2 fixes the odd candidate parity. The other sign convention is obtained by scaling the local signed increment, which is a unit at all primes ≥5 for the two amplitudes 1 and 2. The last two rows are lower bounds for the *uncapped* all-prime version, not an uncapped all-prime construction.

This identifies a real improvement available past the sharp six-gap method, but **only for its published critical word**. It does not lower the universal 4/23 upper bound for all eligible words. In fact the 10-gap rate on this word is below the [known prime-5 worst-case rate 1/8](https://github.com/eliottcassidy2000/math/blob/f6f8721035ba118fd0f347718e06be3d48ba6b31/research/gilbreath-wheel5-exact-worst-case-defect-rate-one-eighth.md), so a global improvement must account for other inputs.

## Exact finite observer

Use the pair of previous point residues (x,y) in the reduced system modulo 35, and the age of the current clean run. On a clean transition the new point is z=2y−x+2d, with d the forced signed difference, and its phase must be a unit. A paid cut picks any unit z and resets age to one. The same cut resets both prime phases because it chooses a *common* z modulo 35. Initialize every pair of units at age one with cost zero. Store minimum cost for each pair and age, normalizing by the minimum at the current time. Since the infinite word is periodic, equality of both the normalized state and input phase proves exact eventual periodicity of the increments, and therefore the claimed densities. Positive tape realizations here are constructed for finite prefixes, not asserted as consecutive prime runs or an infinite integer tape.

```js
function periodic(w,P,R,steps=5000){
 const W=P.reduce((a,b)=>a*b,1);
 const U=Array.from({length:W},(_,i)=>i).filter(i=>P.every(p=>i%p));
 const ix=new Int32Array(W).fill(-1);U.forEach((x,j)=>ix[x]=j);
 const m=U.length, sz=m*m*R;
 const Go=[-1,1].map(d=>U.flatMap(x=>U.map(y=>{let z=(2*y-x+2*d+2*W)%W;return ix[z];})));
 let A=new Uint8Array(sz).fill(127);for(let j=0;j<m*m;j++)A[j*R]=0;
 const seen=new Map(),hist=[];
 let cost=0;
 for(let t=0;t<=steps;t++){
   const phase=t%w.length,a=+w[phase],b=+w[(phase+1)%w.length],c=+w[(phase+2)%w.length];
   if(a===b&&b===c)throw Error("not eligible");
   let key=String.fromCharCode(phase,...A);const prev=seen.get(key);
   if(prev)return {cycle:[prev[0],t,cost-prev[1]],cost,hist:hist.slice(0,12)};
   seen.set(key,[t,cost]);hist.push(cost);
   const sign=(a+b+c)%3===2?1:0;
   const min=new Uint8Array(m).fill(127), B=new Uint8Array(sz).fill(127);
   for(let j=0;j<m*m;j++)for(let i=0;i<R;i++){const v=A[j*R+i];if(v<min[j%m])min[j%m]=v;}
   for(let x=0;x<m;x++)for(let y=0;y<m;y++)B[(x*m+y)*R]=min[x]+1;
   for(let j=0;j<m*m;j++){const z=Go[sign][j];if(z<0)continue;
     if(R===1){const k=(j%m)*m+z;B[k]=Math.min(B[k],A[j]);}
     else for(let i=0;i<R-1;i++)B[((j%m)*m+z)*R+i+1]=A[j*R+i];
   }
   let u=Math.min(...B);for(let i=0;i<sz;i++)if(B[i]!==127)B[i]-=u;
   cost+=u;A=B;
 }
 return null;
}
const w="2121122121122121212121212112212112212122121211";
for(let cap=6;cap<=10;cap++)console.log(cap,periodic(w,[5,7],cap).cycle);
console.log("uncapped",periodic(w,[5],1).cycle,periodic(w,[5,7],1).cycle);
```

Here cap=1 in the code is the separate uncapped mode. The older [matched CRT Ferrers split](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3ae21655ad12a79287af77a18982f6cda1638f56/sources/project11-raw-ferrers-residue-crt-splitting.md) gives the methodological parallel: retain the seam itself before reducing each place, rather than gluing unrelated optimal costs.
