# Ordered distinct prime replacements: an 82-unit finite floor

Yesterday's [displacement relaxation](https://github.com/eliottcassidy2000/math/blob/a589d4445d66faf1827bb7d891bcd06133a7c8d3/research/hardy_gilbreath_prime_address_displacement_20261215.md) allowed each destination prime to be chosen independently. Now require actual odd destination primes in strictly increasing order. In the first 20,000 starts, no depth-26, 64-address fixture of either target parity admits this repair for total displacement ≤80. Since displacement is even, the ordered cost is **at least 82**, compared to independent costs 26 and 32. This is a threshold check, not a claim of sharpness at 82, primality of arbitrary integer edits, or a claim that an ordered replacement is consecutive. The [wheel-rigid model](https://github.com/eliottcassidy2000/math/blob/90831743476e1e0afdf4ad9aee1b31474c05ae1d/research/gilbreath_rigid_odd_wheel_physical_parity_edits_20261215.md) has a distinct per-address constraint and worst-movement objective.

**Exact bounded decoder.** With m=27 and period 32, the adjusted signs must repeat after 32 positions; their five submask-zeta coefficients with masks 27,…,31 vanish. This follows from the [periodic code](https://github.com/eliottcassidy2000/math/blob/ea960503c6abcbe97c8e6e72241b44207fd868fd/research/ramanujan_gilbreath_linear_time_parity_run_distance_20261215.md). Fix the last prime of the first half, choosing from the finite budget's candidates for that coordinate. Pair positions of the same lower address across the two halves. Each pair must have the same sign, since the forced term also repeats, and both halves must stay on their respective sides of the chosen boundary. Process pairs in address order. A state is the two last primes and the five-bit syndrome; keep only the least cumulative cost for each state, since future feasibility depends on these three pieces of data alone. Require terminal syndrome zero. Every ordered assignment appears under its actual boundary. Every accepting state therefore supplies one valid ordered assignment. The maximum allowed displacement at one coordinate is bounded by the global budget, so the sieve contains every possibly relevant prime.

The independent decoder eliminates all but 6,584 starts for parity 0 and 6,536 for parity 1 at this budget. Exact ordered decoding rejects all 13,120 candidates. The suffix table relaxes order inside each half but keeps the fixed boundary and the five-bit syndrome, so it is safe for pruning. In the two independently minimizing fixtures, one closest sign-word reconstruction already shows why independence fails: a chosen nearest prime is used twice or violates order.

```js
const N=300000,S=new Uint8Array(N+1),P=[];
for(let p=2;p<=N;p++)if(!S[p]){if(p>2)P.push(p);for(let j=p*p;j<=N;j+=p)S[j]=1;}
function nearest(p){
 for(let h=1;;h+=2){const a=[p-2*h,p+2*h].filter(x=>x>=3&&x<=N&&!S[x]);if(a.length)return a;}
}
function solve(C,m){
 if(!m)return[C.reduce((s,c)=>s+c[0],0),Array(C.length).fill(0)];
 if(m===C.length)return[C.reduce((s,c)=>s+Math.min(...c),0),C.map(([a,b])=>+(b<a))];
 const q=C.length/2, D=[],g=[];
 for(let j=0;j<q;j++){const[a,b]=C[j],[c,d]=C[j+q];
 if(m<=q){D.push([a+c,b+d]);}else{D.push([Math.min(a+c,b+d),Math.min(a+d,b+c)]);g.push([+(b+d<a+c),+(b+c<a+d)]);}
 }
 const [val,h]=solve(D,m<=q?m:m-q);
 if(m<=q)return[val,[...h,...h]];
 const x=h.map((y,j)=>g[j][y]);return[val,[...x,...x.map((z,j)=>z^h[j])]];
}

const desc=Array.from({length:32},(_,j)=>Array.from({length:5},(_,i)=>j).reduce((s,x,i)=>s|(((x&(27+i))===x)?1<<i:0),0));
function ordered(k,c,B){
 const x=P.slice(k,k+64), a=x[31], b=x[32], options=x.map((v)=>{let A=[];for(let u=v-2*B;u<=v+2*B;u+=2)if(u>=3&&u<=N&&!S[u])A.push([u,u>>1&1,Math.abs(u-v)/2]);return A;});
 let best=B+1;
 // One cut at last left prime; consider every prime in its admissible interval.
 for(const [cut] of options[31]){
 const left=options.slice(0,32).map((ys,j)=>ys.filter(y=>j===31?y[0]===cut:y[0]<cut)),right=options.slice(32).map(ys=>ys.filter(y=>y[0]>cut));
 const suffix=Array.from({length:33},()=>Array(32).fill(Infinity));suffix[32][0]=0;
 const mask=j=>c&&((j&27)===27)?1:0;
 for(let j=31;j>=0;j--){
  let c0=Infinity,c1=Infinity,d0=Infinity,d1=Infinity;
  for(const [,v,w] of left[j])if(v)c1=Math.min(c1,w);else c0=Math.min(c0,w);
  for(const [,v,w] of right[j])if(v)d1=Math.min(d1,w);else d0=Math.min(d0,w);
  const A=[c0+d0,c1+d1]; for(let s=0;s<32;s++)suffix[j][s]=Math.min(A[mask(j)]+suffix[j+1][s],A[mask(j)^1]+suffix[j+1][s^desc[j]]);
 }
 if(suffix[0][0]>=best)continue;
 let layer=new Map([['0,0,0',[0,0,0,0]]]);
 for(let j=0;j<32&&layer.size;j++){
 const J=left[j], K=right[j];
 const next=new Map();
 for(const [z,l,r,s] of layer.values())
  for(const [u,v,w] of J){if(u<=l||z+w>=best)continue;
   for(const [u2,v2,w2] of K){if(u2<=r||v2!==v||z+w+w2>=best)continue;
    const bit=v^(c&&((j&27)===27)), s2=s^(bit?desc[j]:0), z2=z+w+w2;
    if(z2+suffix[j+1][s2]>=best)continue;
    const key=u+','+u2+','+s2;
    if(!next.has(key)||next.get(key)[0]>z2)next.set(key,[z2,u,u2,s2]);
   }
  }layer=next;
 }
 for(const [z,l,r,s] of layer.values())if(!s&&z<best)best=z;
 }
 return best<=B?best:Infinity;
}
function relaxed(k,c){
 const x=P.slice(k,k+64),C=x.map((v,j)=>{let b=(v>>1&1)^(c&&((j&27)===27));const a=[0,0];a[b^1]=Math.abs(nearest(v)[0]-v)/2;return a;});
 return solve(C,27)[0];
}

for(let c=0;c<2;c++){
 const rows=Array.from({length:20000},(_,k)=>[relaxed(k,c),k]).sort((a,b)=>a[0]-b[0]);
 let trials=0,best=40,where=-1;
 for(const [lb,k] of rows){if(lb>best)break;trials++;const n=ordered(k,c,best);
  if(n<Infinity&&(where<0||n<best)){best=n;where=k;text({improved:true,c,best,start:P[k],trials});}}
 text({c,best,where:P[where]??null,trials});
}
```
