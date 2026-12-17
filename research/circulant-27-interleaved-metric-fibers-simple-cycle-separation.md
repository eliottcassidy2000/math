# Simple cycles distinguish interleaved 27-vertex simplex-metric fibers

[Euler's run reversal](https://github.com/eliottcassidy2000/math/blob/9f0b2669ec121ded57bf2e77cc6dd4ccc772f732/research/circulant-packet-metric-fiber-hamiltonian-run-bijection.md) preserves all simple-cycle counts on consecutive-block metric fibers via homogeneous tournament modules. The equivalent assertion is **false for interleaved blocks**. We test the 54 labelled metric fibers at cyclic order 27 with shell partition {1,3}|{2}, using [the shell graph](https://github.com/eliottcassidy2000/math/blob/a0607c4defc0c617871be94254c64f5e62fe746c/research/circulant-tournament-all-prime-power-fibers-shell-connectivity.md) and [its partition census](https://github.com/eliottcassidy2000/math/blob/9819539fe17e169a142c02b88c7c46d1c34aa4b5/research/circulant-tournament-prime-power-shell-partition-census.md).

**Exact results.** These 54 four-chart fibers form six orbits of nine fibers under multiplication of all labels by a unit mod 27. In all 54, the number of simple directed 8-cycles distinguishes the two converse pairs inside each metric fiber. Simple 7-cycles already distinguish them in 36 fibers; lengths 3 through 6 distinguish none. In the other 18 fibers, 8 is the first distinguishing length. No claim here about Hamiltonian **paths**.

Use the mask m on the 13 positive displacement representatives: the i-th sign, i=1,…,13, is +1 iff bit i−1 is on. For example mask 34 and its shell-2 reversal have 6,489,477 and 6,489,801 simple directed 7-cycles; they have the same full labelled simplex metric, hence identical closed-walk traces. For another example mask 107 has 59,261,004 directed simple 8-cycles before the flip and 59,260,140 after, while their simple-cycle counts agree at every smaller length.

| Orbit representative mask | Labelled fibers | Absolute gap at 7 | Absolute gap at 8 |
|---:|---:|---:|---:|
| 34 | 9 | 324 | 54 |
| 41 | 9 | 324 | 2,646 |
| 107 | 9 | 0 | 864 |
| 163 | 9 | 324 | 2,214 |
| 187 | 9 | 0 | 1,728 |
| 419 | 9 | 324 | 378 |

**Method.** An interleaved four-chart fiber at this order consists of a pairing chart, its converse, the chart with shell 2 reversed, and the converse of that reversal. A traversal reversal preserves simple-cycle counts, so there are only two histograms to compare per fiber. Multiplying all vertices by any unit preserves cycle counts and preserves shell labels; hence it suffices to test one fiber per such orbit. The replay also verifies directly that the two tested sign arrays have identical autocorrelations. A simple directed k-cycle through 0 is counted once by rooted self-avoiding walks with a final arc back to 0. Translation ensures each vertex belongs to the same number of cycles, so the global count is the rooted count times 27/k.

```js
const n=27,units=Array.from({length:n-1},(_,i)=>i+1).filter(x=>x%3),seen=new Set(),result=[];
const rep=a=>a.slice(1,14).map(x=>x===1?1:0).join("");
const corr=a=>a.map((_,j)=>a.reduce((s,x,i)=>s+x*a[(i+j)%n],0)).join();
function graph(a){
 let r=0;
 for(let j=2;j<=3;j++){
  let q=3**(j-1),T=Array(3*q).fill(0);
  a.forEach((v,i)=>T[i%(3*q)]+=v);
  for(let b=1;b<q;b++)if(T[b]!==T[b+q]||T[b]!==T[b+2*q]){
   const k=1+Number(b%3===0);
   r|=1<<((k-1)*3+(j-1));
  }
 }
 return r;
}
function cycles(a,K){
 const M=(1<<n)-1;
 const out=a.map((_,i)=>a.reduce((v,w,j)=>a[(j-i+n)%n]===1?v|(1<<j):v,0));
 const ret=M^out[0]^1,H=Array(K+1).fill(0);
 function pop(x){
  x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);
  return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;
 }
 function walk(at,unused,k){
  let x=unused&out[at];H[k+1]+=pop(x&ret);
  if(k+1===K)return;
  while(x){const c=x&-x;x^=c;walk(31-Math.clz32(c),unused^c,k+1);}
 }
 walk(0,M^1,1);return H.map((c,k)=>k?c*n/k:0);
}
for(let m=0;m<8192;m++){
 const a=Array(n).fill(0);
 for(let i=1;i<=13;i++){a[i]=m>>(i-1)&1?1:-1;a[n-i]=-a[i];}
 if(graph(a)!==4||seen.has(rep(a)))continue; // the sole lock is 1–3
 const b=a.map((x,i)=>i%3===0&&i%9!==0?-x:x);
 if(corr(a)!==corr(b))throw Error("metric");
 const orbit=new Set([a,b].flatMap(z=>units.map(k=>rep(z.map((_,i)=>z[i*k%n])))));
 for(const z of orbit)seen.add(z);
 const x=cycles(a,8),y=cycles(b,8);
 if(x.slice(3,7).join()!==y.slice(3,7).join())throw Error("short cycle gap");
 result.push([m,orbit.size/4,Math.abs(x[7]-y[7]),Math.abs(x[8]-y[8])]);
}
if(seen.size!==216||result.map(z=>z.join()).join("|")!==
 "34,9,324,54|41,9,324,2646|107,9,0,864|163,9,324,2214|187,9,0,1728|419,9,324,378")
 throw Error("cycle separation census");
```

Archive transfers: [Pisano periods and the cat-map commutator](https://github.com/eliottcassidy2000/math/commit/e212bd63c231753dc310b7fbd896a52c21588413) distinguish a spectral shadow from a marked action; [Golay unit cycle seams](https://github.com/eliottcassidy2000/math/commit/b47fcdd3568e2a7c63a00dceb1c26db05e3f49be) separate closed walks from physical cycle marks; [odd Fermat cut-parity transfer](https://github.com/eliottcassidy2000/math/commit/1e3b37108b15103ce652607b64b8c6dbd2750804) motivates retaining a finite side read after equalizing the coarse tests.
