# A six-bit residue payment misses only 92 edges of the million

Fix the exact original overload demand of the [sharp 151-entry test](./cauchy-gilbreath-million-right-edges-sharp-146-and-151.md). On the payment side only, replace each entry by its least nonnegative residue modulo q. On the first 1,048,576 half-gap appends from prime 3, the 151-entry misses at q=2,4,8,16,32,64 are respectively 253924, 173155, 96681, 39919, 7735, **92**. Width 300 still leaves respectively 61402, 44000, 26122, 11064, 2245, 32 unpaid. This compares one common scalar budget, not the stronger driver-by-driver matching relaxation.

All entries in the tested 151-prefixes are at most 77. Thus a named Boolean mark e_i≥64 restores exactly 64 units to the residue payment. Of the 92 exceptional edges, 57 need exactly one true mark, 23 need two, seven need three, three need four, and two need five. At 8,421,403 the shortfall is 286: positions 0..4 have values 76,71,70,66,65, and all five marks are necessary. The counts are for certificates on the observed tape, not the number of queries to locate the marks. The demand is still exact; this is coarse certification of payment only.

Replay:
```js
const Q=1048576,N=2**25,R=300,H=146,z=new Uint8Array(N+1),P=[];
for(let i=2;i*i<=N;i++)if(!z[i])for(let j=i*i;j<=N;j+=i)z[j]=1;
for(let i=3;P.length<=Q+1;i+=2)if(!z[i])P.push(i);
const E=new Int32Array(R), qs=[2,4,8,16,32,64], hist=Array(10).fill(0);
const miss151=qs.map(()=>0),miss300=qs.map(()=>0);
let hi=0;
for(let j=0;j<Q;j++){
 let x=(P[j+1]-P[j])/2,n=Math.min(R,j+1),m=0,B=(P[j+2]-P[j+1])/2-1;
 for(let i=0;i<n;i++){
  let t=E[i];E[i]=x;
  if(i<H){if(x>1)B=Math.max(B,m+2*x-1);m+=x;}
  if(i<151)hi=Math.max(hi,x);
  x=Math.abs(x-t);
 }
 for(let k=0;k<qs.length;k++){
  let m=0,d=0;
  for(let i=0;i<n;i++){m+=E[i]&(qs[k]-1);if(i<151)d=m;}
  if(d<B)miss151[k]++;
  if(m<B)miss300[k]++;
  if(k===5)hist[Math.max(0,Math.ceil((B-d)/64))]++;
 }
}
console.log({hi,miss151,miss300,hist});
```
