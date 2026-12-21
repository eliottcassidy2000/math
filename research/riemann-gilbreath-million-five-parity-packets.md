# Five exceptional edges and at most three individual parity reads

On the first 1,048,576 consecutive-prime half-gap appends starting with prime 3, take the certified row-146 binary cutoff and the 151-entry budget of [Cauchy's replay](./cauchy-gilbreath-million-right-edges-sharp-146-and-151.md). Condition on the most recent 146 exact half-gaps and the known binary cutoff. The sharp *actual-transcript* number of individual old-gap parity bits needed to pay this budget is 0 on 1,048,571 edges, 1 on three, 2 on one, and 3 on one. This is a certificate-size census, not a decision rule for choosing which read to query without seeing its answer, nor a lower bound for other renewal methods.

For each edge, compute the demand B as the larger of the next gap minus one and prefix_before_i+2e_i−1 over e_i>1. All such drivers occur among the first 146. Subtract the mass of those 146 entries: if the balance k is positive, we need at least k ones in positions 146..150, zero indexed. There are five unknown older gap parities, nearest first. The five new bits are affine functions of them; the difference masks are exactly (1,3,4,12,21), by Lucas' rule on the difference triangle modulo 2. Thus a candidate read subset S certifies the actual transcript if every flip vector disjoint from S leaves at least k ones.

At the hardest edge ending at 11,116,307 the deficit is two and the actual suffix mask is 18 (ones at offsets 1,4). The unique minimal read subset has mask 19: read old-gap parities at offsets 0,1,4. Fixing only two named old parities always leaves a consistent completion with fewer than two ones. This statement conditions on the binary-cutoff certificate; it does not independently certify that cutoff from the three bits.

Replay:
```js
const Q=1048576, R=151, H=146, N=2**25, z=new Uint8Array(N+1), P=[];
for(let i=2;i*i<=N;i++)if(!z[i])for(let j=i*i;j<=N;j+=i)z[j]=1;
for(let i=3;P.length<=Q+1;i+=2)if(!z[i])P.push(i);
const e=new Int32Array(R), hist=Array(6).fill(0), records=[], f=[1,3,4,12,21];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
for(let j=0;j<Q;j++){
 let x=(P[j+1]-P[j])/2,m=0,b=(P[j+2]-P[j+1])/2-1;
 for(let i=0;i<Math.min(R,j+1);i++){
  const old=e[i]; e[i]=x;
  if(i<H){if(x>1)b=Math.max(b,m+2*x-1);m+=x;}
  x=Math.abs(x-old);
 }
 if(b<=m){hist[0]++;continue;}
 if(j<R-1)throw Error("short edge");
 let base=0;
 for(let i=0;i<5;i++){if(e[H+i]>1)throw Error("not binary");base|=e[H+i]<<i;}
 const good=Array.from({length:32},(_,d)=>pc(f.reduce((v,a,i)=>v|((pc(a&d)%2)<<i),0)^base)>=b-m);
 let best=6, subsets=[];
 for(let s=0;s<32;s++)if(pc(s)<=best&&good.every((v,d)=>v||(s&d))){
  if(pc(s)<best){best=pc(s);subsets=[];} subsets.push(s);
 }
 hist[best]++;records.push([j+1,P[j+1],b-m,base,best,subsets]);
}
console.log(hist,records);
// [1048571,3,1,1,0,0]; hardest edge [733725,11116307,2,18,3,[19]]
```
