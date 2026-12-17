# Exact edit distance to a run of zero Gilbreath cube scans

[Four consecutive zero three-cube scans](https://github.com/eliottcassidy2000/math/blob/ef9c1fb8c9ef975a1b1ea5e01f8b24bc9c155ab9/research/hardy-gilbreath-sliding-cube-scan-sharp-periodicity.md) force even-parity period eight in the P-delayed difference of the raw half-gap signs. What is the least number of **raw bits** to edit to force that event? The answer is a path-minority calculation with one parity correction. At P=32,768, the minimum over all eligible four-endpoint runs through prime one million is **16,035 raw bit flips**. This is a finite distance to the zero event, not a prime correlation estimate or a lower bound on the number of odd cube faces.

## Any number of scans above the threshold

For 1≤d<m let P=2^m, Q=2^d and L≥Q/2. Use chronological raw bits x on 2P+L−1 sites and t_i=x_i XOR x_(i+P). The target is t_i=b_(i mod Q) for an even-parity word b of length Q. For each residue r modulo P, the raw sites r,r+P,… form a path of n_r vertices. Since Q divides P, prescribing one b_q with q=r mod Q fixes *every* edge XOR on that path. A candidate edited path is constant if b_q=0 and alternating if b_q=1. In either case its first bit is free. With nonnegative raw edit costs, choose the cheaper of its two possible orientations (equivalently, a weighted minority on the original bits after undoing the alternating pattern when needed).

For q mod Q accumulate those path minima as C_q(0), C_q(1). Choose the cheaper for each q. If the resulting b word has odd parity, add the smallest difference |C_q(0)−C_q(1)| and change that q. If a tie exists it can absorb the parity correction at zero cost. This is exact because paths are disjoint, and an odd collection of choices changed from any optimum necessarily includes one difference at least the minimum. Thus the decoder is linear in tape length and returns an actual repair. It uses the same named-lane principle as the [two-block edit criterion](https://github.com/eliottcassidy2000/math/blob/45e3d38077c5a43c7fa4d033b5652980cef5575e/research/weil-gilbreath-constant-dyadic-band-exact-gap-edit-distance.md), but the lane labels now form an even-parity word rather than a single stipulated repetition.

## Fast rolling scan and census

For L=4, only three paths have two edges; all others have one. Count edges disagreeing with b_q and subtract one for each two-edge path on which both edges disagree: one middle-bit change repairs both. This gives a rolling histogram in eight classes with only three corrections per endpoint. The last endpoint column below is the prime ending the earliest minimizing four-endpoint run. Bits are the parities of half-gaps between successive odd primes starting at 3.

| Width P | Eligible four-endpoint runs | Minimum raw flips | Last prime of first minimizer | Ties |
|---:|---:|---:|---:|---:|
|256|77,982|91|377,617|4|
|1,024|76,446|442|54,269|4|
|4,096|70,302|1,892|116,141|1|
|32,768|12,958|16,035|824,437|2|

There were no zero-cost runs. The distance is to an exact simultaneous target, not to either a single constant parity band or a small positive face count.

## Fair limiting distance, not a prime prediction

Keep Q,L fixed and let P grow dyadically. Under independent fair raw bits the t_i are independent fair bits (edge XORs of a disjoint union of paths). The correction for paths having two edges is uniformly bounded by L−1. Drop the last L−1 edges temporarily and let Z_q be the standardized imbalance of the P/Q bits in residue q. The Z_q converge jointly to independent standard normals. The optimal unconstrained edit cost is (P−sqrt(P/Q)∑|Z_q|)/2. An odd number of negative imbalance signs forces a parity correction sqrt(P/Q) min_q |Z_q|. Consequently the deficit of the exact cost from P/2, divided by sqrt(P), converges to

    (∑ |G_q| − 2 J min |G_q|) / (2 sqrt(Q)),

where the G_q are independent standard normals and J is the parity of their negative signs. J is fair and independent of the absolute values. This supplements the [Granville sieve's asymptotic cube fairness](https://github.com/eliottcassidy2000/math/blob/b871d5132c39f7f62d26f7ca2d575494a5d2a64e/research/gilbreath-granville-named-cubes-and-local-sparse-word-normality.md) only as a *separate iid benchmark*. Neither statement supplies this edit lower bound uniformly at growing widths on actual consecutive primes.

## Replay

The rolling decoder is compared with an explicit per-path decoder and all 128 even patterns in 300 synthetic pilots. Selected real endpoints are cross-checked against direct per-path decoding.

```js

function optimum(C0,C1){let base=0,par=0,pen=Infinity;
 for(let q=0;q<C0.length;q++){
 base+=Math.min(C0[q],C1[q]);par^=+(C1[q]<C0[q]);pen=Math.min(pen,Math.abs(C1[q]-C0[q]));
 }return base+(par?pen:0);
}
function direct(x,P,Q,L){
 const C0=Array(Q).fill(0),C1=Array(Q).fill(0);
 for(let r=0;r<P;r++){
 let a=0,b=0,n=0;
 for(let i=r;i<2*P+L-1;i+=P){a+=x[i];b+=x[i]^(n%2);n++}
 C0[r%Q]+=Math.min(a,n-a);C1[r%Q]+=Math.min(b,n-b);
 }return optimum(C0,C1);
}
function scan(raw,pr,P,Q=8,L=4){
 const M=P+L-1;if(L>P+1)throw Error('scan assumes at most two edges per path');
 const T=Uint8Array.from({length:raw.length-P},(_,i)=>raw[i]^raw[i+P]);
 const Z=Array(Q).fill(0),O=Array(Q).fill(0);
 function bump(i,s){(T[i]?O:Z)[i%Q]+=s}
 for(let i=0;i<M;i++)bump(i,1);
 let min=Infinity,hits=0,w=0,max0=-1,zero=0,count=0;
 for(let a=0;a+M<=T.length;a++){
  const X=O.slice(),Y=Z.slice();
  for(let i=a;i<a+L-1;i++)if(T[i]===T[i+P]) (T[i]?X:Y)[i%Q]--;
  const c=optimum(X,Y);count++;
  if(a%10007===0 && c!==direct(raw.slice(a,a+2*P+L-1),P,Q,L))throw Error('direct mismatch');
  if(c<min){min=c;hits=1;w=pr[a+2*P+L-2]}else if(c===min)hits++;
  if(c===0){if(max0<0)max0=a;zero++}
  if(a+M<T.length){bump(a,-1);bump(a+M,1)}
 }
 return {P,Q,L,count,min,prime:w,hits,zero};
}
function gaps(B){
 const comp=new Uint8Array(B+1),raw=[],pr=[];let last=0;
 for(let p=2;p<=B;p++)if(!comp[p]){
  if(p*p<=B)for(let j=p*p;j<=B;j+=p)comp[j]=1;
  if(p>=3){if(last){raw.push(((p-last)/2)%2);pr.push(p)}last=p}
 }return [raw,pr];
}
let seed=445;
const rand=n=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n;
for(let i=0;i<300;i++){
 const P=16,Q=8,L=4,x=Array.from({length:2*P+L-1},()=>rand(111)%2);
 let best=Infinity;
 for(let u=0;u<256;u++){
  let parity=0;for(let j=0;j<8;j++)parity^=(u>>j)&1;
  if(parity)continue;
  let w=0;
  for(let r=0;r<P;r++){
   let n=0,h=0;for(let j=r;j<x.length;j+=P){h+=x[j]^((n%2)*((u>>(r%Q))&1));n++}
   w+=Math.min(h,n-h);
  }
  best=Math.min(best,w);
 }
 if(best!==direct(x,P,Q,L)||best!==scan(x,[],P,Q,L).min)throw Error('exhaustive pilot');
}
const [raw,pr]=gaps(1000000);
const table=[256,1024,4096,32768].map(P=>scan(raw,pr,P));

if(table.map(r=>r.min).join(',')!=='91,442,1892,16035')throw Error('census');
console.log(table);
```
