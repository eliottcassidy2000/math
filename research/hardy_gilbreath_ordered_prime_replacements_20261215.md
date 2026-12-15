# Ordered distinct prime replacements: a 50-unit finite floor

Yesterday's [displacement relaxation](https://github.com/eliottcassidy2000/math/blob/a589d4445d66faf1827bb7d891bcd06133a7c8d3/research/hardy_gilbreath_prime_address_displacement_20261215.md) allowed each destination prime to be chosen independently. Now require actual odd destination primes in strictly increasing order. In the first 20,000 starts, no depth-26, 64-address fixture of either target parity admits this repair for total displacement ≤48. Since displacement is even, the ordered cost is **at least 50**, compared to independent costs 26 and 32. This is a threshold check, not a claim of sharpness at 50, primality of arbitrary integer edits, or a claim that an ordered replacement is consecutive. The [wheel-rigid model](https://github.com/eliottcassidy2000/math/blob/90831743476e1e0afdf4ad9aee1b31474c05ae1d/research/gilbreath_rigid_odd_wheel_physical_parity_edits_20261215.md) has a distinct per-address constraint and worst-movement objective.

**Exact bounded decoder.** With m=27 and period 32, the adjusted signs must repeat after 32 positions; their five submask-zeta coefficients with masks 27,…,31 vanish. This follows from the [periodic code](https://github.com/eliottcassidy2000/math/blob/ea960503c6abcbe97c8e6e72241b44207fd868fd/research/ramanujan_gilbreath_linear_time_parity_run_distance_20261215.md). Fix the last prime of the first half, choosing from the finite budget's candidates for that coordinate. Pair positions of the same lower address across the two halves. Each pair must have the same sign, since the forced term also repeats, and both halves must stay on their respective sides of the chosen boundary. Process pairs in address order. A state is the two last primes and the five-bit syndrome; keep only the least cumulative cost for each state, since future feasibility depends on these three pieces of data alone. Require terminal syndrome zero. Every ordered assignment appears under its actual boundary. Every accepting state therefore supplies one valid ordered assignment. The maximum allowed displacement at one coordinate is bounded by the global budget, so the sieve contains every possibly relevant prime.

The independent decoder eliminates all but 311 starts for parity 0 and 348 for parity 1 at this budget. Exact ordered decoding rejects all 659 candidates. In the two independently minimizing fixtures, one closest sign-word reconstruction already shows why independence fails: a chosen nearest prime is used twice or violates order.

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
 let layer=new Map([['0,0,0',[0,0,0,0]]]);
 for(let j=0;j<32&&layer.size;j++){
 const J=options[j].filter(y=>j===31?y[0]===cut:y[0]<cut), K=options[j+32].filter(y=>y[0]>cut);
 const next=new Map();
 for(const [z,l,r,s] of layer.values())
  for(const [u,v,w] of J){if(u<=l||z+w>=best)continue;
   for(const [u2,v2,w2] of K){if(u2<=r||v2!==v||z+w+w2>=best)continue;
    const bit=v^(c&&((j&27)===27)), s2=s^(bit?desc[j]:0), z2=z+w+w2;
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
for(const [p,c] of [[48989,0],[49019,1]])text({p,c,ordered:ordered(P.indexOf(p),c,24)});
for(let c=0;c<2;c++){
 let cnt=0, exact=0, best=24, where=-1; for(let k=0;k<20000;k++){if(relaxed(k,c)>best)continue;cnt++;const n=ordered(k,c,best);if(n<Infinity){exact++;if(where<0||n<best){best=n;where=k;}}}
 text({c,best,where:P[where]??null,cnt,exact});
}
```
