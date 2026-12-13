# First perfect rank-four XOR seam for the A203069 readout

The first dyadic width permitting a parity-crossing rank-four XOR kernel whose opposite-parity repair sums are all composite is **16,384**. There are exactly three such kernels at that width. The minimum natural bandwidth is **16,363**, and the minimum bandwidth in the restricted A203069 order is **16,365**, attained by the same unique kernel. This extends the known [rank-three census](https://github.com/eliottcassidy2000/math/commit/d9809576d2cb3624184602b77f817bd2a3e3ec4f) and does not change its 64-row minimum of 224 repairs.

| Width | Good odd masks | Perfect rank-three kernels | Perfect rank-four kernels |
|---:|---:|---:|---:|
| 64 | 2 | 0 | 0 |
| 128 | 5 | 0 | 0 |
| 256 | 5 | 0 | 0 |
| 512 | 15 | 7 | 0 |
| 1024 | 16 | 8 | 0 |
| 2048 | 25 | 46 | 0 |
| 4096 | 32 | 91 | 0 |
| 8192 | 56 | 331 | 0 |
| 16384 | 83 | 882 | 3 |

Widths 2, 4, 8, 16 and 32 have at most one good odd mask. The three odd cosets at width 16,384 are:
```
8119  8127  8183  8191  16311 16319 16375 16383
8179  8183  8187  8191  16369 16373 16377 16381
11519 11759 12031 12271 15611 15851 16123 16363
```

## Exhaustiveness

For zero-based row labels x,y linked by x XOR y = d, their one-based sum is d+2+2s for any submask s of (q−1) XOR d, and no other value occurs. Sieve those sums for every odd d to form G. A parity-crossing rank-r linear kernel is determined by its odd coset S, an affine (r−1)-flat within G: its even half is S XOR u for any u in S. Conversely every such flat gives a kernel. Starting from singleton flats, enumerate all affine extensions by adjoining a parallel translate S XOR u XOR t that is disjoint from S and lies in G. Every next-dimensional flat splits into two translates of a hyperplane in that flat, so this is exhaustive. Sorting and deduplicating the odd cosets counts kernels, not representatives or bases. For bandwidth use every nonzero element of the full kernel, not just its good odd elements. The natural span for each difference d is d (take x=0); for restricted positional span, replay the greedy permutation until all first q labels have appeared.

The arithmetic filter and the flat test are deliberately separate. [The shifted-prime pooling result](https://github.com/eliottcassidy2000/math/commit/e7c8690eeadeeebb5e6f7f2f1b3804e9f2342580) gives a small relative bandwidth on sufficiently large subsequences at fixed rank; the nearly full bandwidth at this first rank-four width is not an asymptotic lower bound.

## Replay (JavaScript)

```js
function scan(q){
 const prime=new Uint8Array(8*q+1).fill(1);prime[0]=prime[1]=0;
 for(let p=2;p*p<=8*q;p++)if(prime[p])for(let j=p*p;j<=8*q;j+=p)prime[j]=0;
 const good=[],G=new Set;
 for(let d=1;d<q;d+=2){const free=(q-1)^d;let s=free;for(;;){if(prime[d+2+2*s])break;if(!s){good.push(d);G.add(d);break;}s=(s-1)&free;}}
 const pos=new Int32Array(q),used=new Uint8Array(8*q+1); let old=1,k=1; used[1]=1;
 while(k<q){let v=old%2?2:1;for(;;v+=2){if(old+v>=prime.length)throw Error("sieve short");if(!used[v]&&!prime[old+v])break;}used[v]=1;old=v;if(v<=q)pos[v-1]=k++;}
 let C=good.map(x=>[x]), ranks=[], span=new Map;
 for(let r=1;C.length;r++){
  let lo=q, lp=q,n=0,w; let N=new Map;
  for(const S of C){
   const ds=S.concat(S.slice(1).map(x=>x^S[0]));lo=Math.min(lo,Math.max(...ds));
   const p=Math.max(...ds.map(d=>{if(!span.has(d)){let z=0;for(let x=0;x<q;x++)z=Math.max(z,Math.abs(pos[x]-pos[x^d]));span.set(d,z);}return span.get(d);}));
   if(p<lp){lp=p;n=0;w=S;}if(p===lp)n++;
   const inS=new Set(S);
   for(const t of good){if(t<=S[0]||inS.has(t))continue;const A=S.map(u=>u^S[0]^t);if(Math.min(...A)!==t||!A.every(u=>G.has(u)))continue;const both=S.concat(A).sort((a,b)=>a-b);N.set(both.join(","),both);}
  }ranks.push({r,count:C.length,natural:lo,pos:lp,minimizers:n,w,all:r>=4?C:undefined});C=[...N.values()];
 }return {q,good:good.length,ranks};
}
for(let q=2;q<=16384;q*=2) console.log(JSON.stringify(scan(q)));
```

## Actual successor check

In the displayed coset order, the three kernels capture respectively four, three, and zero actual A203069 transitions with both endpoints at most q. The first captures 4095→4098, 4097→4096, 8193→8192 and 8191→8194. The second captures 4095→4098, 4097→4096 and 8190→8193. The uniquely shortest perfect kernel is the one with no actual successors. This check uses successive terms of the full permutation, not adjacency after restricting to the first q labels. In the replay, during the greedy loop record (old,v) only if both are at most q, and for each kernel keep a recorded transition exactly when (old−1) XOR (v−1) lies in its odd coset.
