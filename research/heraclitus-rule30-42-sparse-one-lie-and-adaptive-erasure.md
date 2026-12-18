# A 42-read Rule 30 repair and exact adaptive erasure

The [36/43 sparse result](https://github.com/eliottcassidy2000/abstract-structures/blob/bf3cb5503a78c5c894c59c84848e0bd79b47da4c/abstract-concepts/rule30-fixed-sparse-fault-tolerant-pivot-decoders.md) gives a 43-offset fixed bank for one erroneous answer at left pivot −41, with N=131072 phases. The fixed one-lie upper bound improves to **42** (lower bound stays 22). All offsets in the new bank are different even modulo the half-period. There is no new assertion about optimality of the fixed budget or an improvement to the fixed 36-read erasure witness.

For the search start with the same clean 29-offset bank. Keep only the 8796 pairs with distance below three. Draw candidate offsets, score a new separation with weight 3 when it settles the pair and weight 2 otherwise, append the highest-scoring tested unused offset, and update the short list. One run leaves these counts:

    8796, 4976, 2846, 1660, 1008, 616, 388, 256, 158, 88, 50, 24, 8, 0

The check below is independent of that search. Split the 42 coordinates into three parts. A pair differing in fewer than three coordinates agrees on at least one part, so checking all corresponding buckets is exhaustive. The explicit bank is small enough for an exact direct replay on all phases.

## One flagged erasure with adaptive reads: 18, exactly

The [clean adaptive tree](https://github.com/eliottcassidy2000/abstract-structures/blob/bf3cb5503a78c5c894c59c84848e0bd79b47da4c/abstract-concepts/rule30-pivot-adaptive-information-limit-static-separation.md) reads 17 offsets, chosen without reusing an offset class modulo the half-period along each path. In fact its root reads offset 0, and every subsequent balanced difference read uses an offset that has not been seen before: an earlier read and the root bit are already fixed on the current branch. When a reply at offset s is flagged erased, probe s+N/2 modulo N and complement the answer using antiperiodicity. Continue the original tree. The two physical probes use distinct offsets modulo N, and no ancestor or descendant on that path uses the substitute class. This uses at most 18 probes. An adversary erasing the first reply leaves only binary outcomes thereafter; distinguishing N=2^17 possibilities still needs 17 un-erased replies. Thus 18 is also necessary. This argues for an erasure, not an unflagged lie.

At the companion Rule 90 half-period word, the clean 17-step interval-bisection tree and the same complementary fallback give the same exact adaptive erasure budget. The dramatic Rule 30 versus Rule 90 separation in fixed sparse banks therefore does not appear in this adaptive model. None of this addresses the infinite Rule 30 moving center.

```js
const N=131072,L=N/2,mask=N-1,w=new Uint8Array(N);let x=1n;for(let i=0;i<N;i++){w[i]=Number((x>>41n)&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<43n)-1n);}
const pc=(x)=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
function bad(S,d,lim=1e8){
 const lo=new Int32Array(N),hi=new Int32Array(N),code=new Float64Array(N);
 for(let i=0;i<N;i++){let a=0,b=0;for(let j=0;j<S.length;j++){if(j<23)a|=w[(i+S[j])&mask]<<j;else b|=w[(i+S[j])&mask]<<(j-23);}lo[i]=a;hi[i]=b;code[i]=a+2**23*b;}
 const seen=new Set(), out=[];
 for(let k=0;k<d;k++){let l=Math.floor(k*S.length/d),r=Math.floor((k+1)*S.length/d),mod=2**(r-l),shift=2**l;const head=new Int32Array(mod).fill(-1),next=new Int32Array(N);
 for(let i=0;i<N;i++){const c=Math.floor(code[i]/shift)%mod;
  for(let j=head[c];j>=0;j=next[j]){const ds=pc(lo[i]^lo[j])+pc(hi[i]^hi[j]);if(ds<d){const ky=i*N+j;if(!seen.has(ky)){seen.add(ky);out.push([i,j,ds]);if(out.length>=lim)return out;}}}
  next[i]=head[c];head[c]=i;
 }}
 return out;
}


const S=[0,41494,47275,31479,29144,65466,3401,51975,52754,6586,62016,48389,50613,47684,5394,35926,44871,15368,18078,62816,23773,23478,65473,29882,36978,41288,42519,13730,241,31859,36250,60399,26068,33535,23475,59344,48888,39584,9166,19665,22238,45899];
if(S.length!==42||new Set(S).size!==42||S.some(s=>s<0||s>=L)||bad(S,3,1).length)throw Error("invalid 42-bank");
for(let t=0;t<L;t++)if(w[t]===w[t+L])throw Error("antiperiodicity");
```
