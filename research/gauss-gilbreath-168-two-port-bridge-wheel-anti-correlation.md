# A literal two-port bridge in the 168-span Gilbreath witness

Euler's [shortest admissible tapes](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md) and Parmenides' [wheel phases for their bridges](https://github.com/eliottcassidy2000/abstract-structures/blob/e51acff6ff215236078ed018d6be555bb15479ec/research/gilbreath-bridge-exact-wheel-phase-fibers.md) keep intermediate sites after span compression. On the shortest *observed* span-168 bridge in [Weil's census](https://github.com/eliottcassidy2000/math/blob/021896c80cca6ccf10a8ad18c333d1244458c576/research/weil-gilbreath-actual-first-drop-pairs-minimum-through-100-million.md), there are **two** independently possible sites in the sense of realizable wheel masks, but they are not independent random variables.

The mandatory prime offsets, relative to the first prime, are
`B=(0,2,6,50,62,78,90,92,96,108,152,168)`.
It is the disjoint bridge from 78 to 90. The interior odd-prime candidates at offsets 82, 84, 88 are forced composite by 3, 5, 3 respectively once the mandatory sites are taken to be large primes. The two remaining candidates are x=80, y=86. At the wheel through 17, the conditional counts over mandatory-admissible starting phases, in order neither, x only, y only, both, are proportional to **1,9,2,12**. This is the first primorial wheel exhibiting all four masks. The actual translation 69,074,561 exhibits y only; its x site is composite with factor 43, invisible to the wheel through 41.

## Proof and the additive/multiplicative distinction

At a prime p, let a_p=p−ν_p(B), the number of allowable residues for the starting point. A candidate t removes one phase iff its negative residue was still allowed. Through 11 neither candidate removes anything. At 13 only y removes a phase (one of three), and at 17 each removes one (distinct) phase out of eight. Combining the two local masks by bitwise AND gives the stated counts. At 2,3,5,7,11 each allowable phase passes both reads, so their common product cancels in conditional probabilities.

More generally, for slots whose active forbidden residues at each prime are distinct, wheel survival of the whole set is at most the product of marginal survival probabilities. At p the joint local factor is 1−k/a_p versus (1−1/a_p)^k, where k active slots remain. This is strict if k≥2 and all individual survival probabilities are positive. For x,y the difference is 6; the only possible coincident forbidden residues are at 2,3, where neither port is active. At 17 alone the joint/product ratio is 48/49. No other wheel prime reverses it.

Under the Hardy–Littlewood prime-tuple asymptotic, this same ratio survives as a nontrivial limiting constant for primality *conditional on all mandatory sites being prime*. In the ratio P(x and y prime | B prime) / (P(x prime | B prime) P(y prime | B prime)), logarithmic factors cancel and the usual (1−1/p) powers cancel as well. The remaining Euler product runs over primes where both ports are active and has factor a_p(a_p−2)/(a_p−1)^2. It converges to a positive number strictly below 1 since a_p=p−12 for p>168. This is a conditional prediction, not an asymptotic established for primes here. For example, the wheel allowing four masks does not imply that any prescribed mask occurs unconditionally.

## Actual-prime extension

Independent rolling census through **150,000,000** gives the same minima, 168 for 1–4 bits and 106,000 for 5 bits, each *unique* at its precision within that scan. It excludes higher-precision pairs of span at most 311,004 within the same cutoff, not arbitrary spans for those precisions. This checks all lengths of the physical bridge up to the span cutoff. The 106,000 tape is not compact; see Weil's note. The marked windows are interior to the prime sequence, so neither result speaks to the prime-2 origin of Gilbreath's conjecture.

The search keeps all recent starts, not just the latest, to count equality of record spans as well as finding the minimum. Its key contains the common literal endpoints, window span, and ordered fifteen valuations including infinity. The middle positions have the same sum, so the valuation of their difference establishes every agreeing dyadic precision. Discard starts whose *end* is too far back, a safe weaker pruning than checking their start.

```js
function scan(N,H=2400){
 const bad=new Uint8Array((N>>1)+1);
 for(let p=3;p*p<=N;p+=2)if(!bad[p>>1]) for(let n=p*p;n<=N;n+=2*p)bad[n>>1]=1;
 const T=[],M=new Map(),best=Array(12).fill(null),queue=[];let j=0;
 const s2=x=>x===0?99:31-Math.clz32(x&-x);
 for(let p=3;p<=N;p+=2)if(!bad[p>>1]){
  T.push(p);if(T.length<6)continue;if(T.length>6)T.shift();
  while(j<queue.length&&queue[j].end-p<-H){const z=queue[j++]; const a=M.get(z.key);if(a[0]!==z)throw Error("queue");a.shift();if(!a.length)M.delete(z.key);}
  if(j>100000){queue.splice(0,j);j=0;}
  let A=T.slice(1).map((v,i)=>(v-T[i])/2);const h=A; if(h[1]<2*h[0])continue;
  const V=[]; let prev=A[0],d=0,k=0;
  for(;;){
   V.push(...A.map(s2));
   if(!d&&A[0]<prev){if(!A[0]){d=-1;break;} d=k;}
   if(A.length===1)break;
   prev=A[0];A=A.slice(1).map((v,i)=>Math.abs(v-A[i]));k++;
  }
  if(d<2)continue;
  const key=[h[0],h[1],h[4],p-T[0],...V].join(), row={end:p,start:T[0],h,d,key};
  const a=M.get(key)??[];
  for(const z of a)if(z.d!==d&&p-z.start<=H){
   let b=s2(z.h[2]-h[2]);if(b===99)throw Error("identical");const w=p-z.start;
   for(let s=0;s<Math.min(b,best.length);s++)if(!best[s]||w<best[s].w)best[s]={w,old:z,new:row,count:1};else if(w===best[s].w)best[s].count++;
  }
  a.push(row);M.set(key,a);queue.push(row);
 }
 return best;
}
const r=scan(150000000,311004);
if(r.slice(0,5).map(z=>[z.w,z.count].join(":")).join()!=="168:1,168:1,168:1,168:1,106000:1"||r.slice(5).some(Boolean))throw Error("census");
const B=[0,2,6,50,62,78,90,92,96,108,152,168],X=80,Y=86;
let v=[0,0,0,1];
for(const p of [2,3,5,7,11,13,17]){
 let loc=[0,0,0,0], w=[0,0,0,0];
 for(let a=0;a<p;a++)if(B.every(b=>(a+b)%p))loc[Number((a+X)%p!==0)+2*Number((a+Y)%p!==0)]++;
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)w[i&j]+=v[i]*loc[j];
 v=w;
}
if(v.join()!=="2,18,4,24")throw Error("wheel");
if(43*1606387!==69074561+80)throw Error("compositeness");
```
