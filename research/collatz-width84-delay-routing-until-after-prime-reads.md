# Reading the width-84 routing bit late is strictly cheaper

Keep the [width-84 shared minimum inventory and one Boolean routing bit](https://github.com/eliottcassidy2000/math/blob/0b3b0e4edda3822d738b205bbf4fe9f6a57b7774/research/collatz-width84-one-bit-mixed-price-order-frontier.md), with the four atomic labels (branch, has more than 54 odds). Charge one unit per live row and one per live parity at each prime, plus ρ per row that actually reads the bit. Let the common order run some primes **before** asking for the bit, then choose separate orders on the two remaining sides. The resulting lower envelope has exactly six lines:

| Rows routed | Arithmetic cost before routing charge | Shared prefix before routing | One attaining bit, up to reversal |
|---:|---:|---|---|
| 2335 | 14579 | empty | Exactly 54 odds |
| 1258 | 14782 | 17 | Exactly 54 odds |
| 150 | 15037 | 19,17,769,97,577 | Branch 0 |
| 36 | 15072 | 19,17,769,97,193,31,5 | Branch 1 and more than 54 odds |
| 3 | 15087 | 19,17,769,97,577,7,73,5,193,31 | Exactly 54 odds |
| 0 | 15089 | No routing | none |

Multiply the first column by ρ and add it to the second. The successive breakpoints are
`203/1077, 255/1108, 35/114, 5/11, 2/3`.
For example, at ρ=1/4, read just 150 bits after five shared primes. This costs **15,074.5** units, below the no-route cost **15,089** and the best upfront-route cost **15,162.75**. The result prices the same thirteen inventories, not a new prime menu or a different Collatz exclusion.

## Exact recurrence

Fix one inventory. For each queried subset U, count live rows and parities by the usual subset sums, separately for each atomic class. A forward subset DP computes the minimum shared arithmetic cost of reaching U. For any prescribed side S of a split, a backward subset DP computes the minimum remaining arithmetic cost from U using only the rows belonging to S. The split line at U has slope equal to the number of live rows there and intercept equal to the shared prefix cost plus the two optimized side costs. If either side has no live rows, there is no benefit over an unrouted order. Add the no-route line, then take the lower convex envelope over all subsets, seven distinct splits, and thirteen shared inventories. The queried subset is the full state because these are exact deterministic phase masks. Each policy uses at most one label bit per row, and the choice to defer it uses only prior prime queries.

Replay: load M, P, opt and core as in the [minimum inventory census](https://github.com/eliottcassidy2000/math/blob/c1705281826c40fcac877da2a4020b7332a8a309/research/collatz-width84-two-prefixes-sharp-12-prime-final-bank-selective-ternary.md), before its final driver.

```js
const bb=opt(core(M,P,1),P,true).banks;
function lines84(M,P,banks,L=1){
 const groups=4,fullG=(1<<groups)-1,R=[];
 for(const b of banks){
  const n=b.length,N=1<<n,F=N-1,I=b.map(p=>P.indexOf(p));
  const T=Array.from({length:groups},()=>[new Int32Array(N),new Int32Array(N)]);
  for(const r of M){
   let x=0,y=0;for(let i=0;i<n;i++){const m=r.u[I[i]][1];if(!(m&1))x|=1<<i;if(!(m&4))y|=1<<i;}
   const [a,c]=T[2*r.i+(r.h>54)];a[x]++;a[y]++;a[x|y]--;c[x]++;c[y]++;
  }
  for(const [a,c] of T)for(let k=1;k<N;k<<=1)for(let i=0;i<N;i++)if(i&k){a[i]+=a[i^k];c[i]+=c[i^k];}
  const C=[null],D=[null],O=[null];
  for(let s=1;s<=fullG;s++){
   const a=new Int32Array(N),c=new Int32Array(N),f=new Float64Array(N),o=new Int8Array(N);
   for(let i=0;i<groups;i++)if(s>>i&1)for(let u=0;u<N;u++){a[u]+=T[i][0][F^u];c[u]+=T[i][1][F^u];}
   for(let u=F-1;u>=0;u--){
    let best=Infinity;for(let j=0;j<n;j++)if(!(u>>j&1)&&f[u|1<<j]<best){best=f[u|1<<j];o[u]=j;}
    f[u]=a[u]+L*c[u]+best;
   }
   C[s]=[a,c];D[s]=f;O[s]=o;
  }

  const W=C[fullG][0],X=C[fullG][1],FWD=new Int32Array(N).fill(1000000000),BE=new Int16Array(N);FWD[0]=0;
  for(let u=0;u<F;u++)for(let j=0;j<n;j++)if(!(u>>j&1)){
   const v=u|1<<j,z=FWD[u]+W[u]+L*X[u];if(z<FWD[v]){FWD[v]=z;BE[v]=j;}
  }
  R.push([0,FWD[F],F,0,b]);
  for(let u=0;u<F;u++)if(W[u])for(let s=1;s<fullG;s+=2)
   if(C[s][0][u]&&C[fullG^s][0][u]){
    const path=[];for(let t=u;t;t^=1<<BE[t])path.unshift(b[BE[t]]);
    R.push([W[u],FWD[u]+D[s][u]+D[fullG^s][u],u,s,b,path]);
   }
 }
 R.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 let best=Infinity;const Q=[];
 for(const a of R)if(a[1]<best){Q.push(a);best=a[1];}
 const H=[],cross=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
 for(const a of Q){while(H.length>1&&cross(H.at(-2),H.at(-1),a)<=0)H.pop();H.push(a);}
 return H.reverse();
}
const best=lines84(M,P,bb);
if(JSON.stringify(best.map(a=>a.slice(0,2)))!=="[[2335,14579],[1258,14782],[150,15037],[36,15072],[3,15087],[0,15089]]")throw Error("routing envelope");
text(best);
```
