# Greedy binary horizons fill 726 more prefixes of the eight-append panel

[Shannon's eight-append panel](https://github.com/eliottcassidy2000/math/blob/426efc7d3a684a80de9f1c532265ee819255ad7a/research/shannon-gilbreath-million-prefix-81-power-eight-rectangles.md) uses predetermined windows from every actual prefix of length at least 2,208 half-gaps. Taking each prefix's exact binary entry and moving each horizon as early as the all-phase condition permits extends the contiguous coverage back to **length 1,482**, for **1,047,095 contiguous prefixes** among the first 1,048,576. There are also 48 certified shorter prefixes (first at length 1,386), so the combined count is **1,047,143**. Every certified prefix allows all 81^8 successive positive hypothetical lists. The first 2,207 prefixes all pass the same previously verified leading wall; failure of the new certificate is not failure of the conjecture.

## Why the greedy certificate is exact in its own model

Let h_j be the common binary entry after j appends. On a candidate interval beginning there, the exact minimum over the possible j-dimensional Pascal phase is a nondecreasing function of the right endpoint and a nonincreasing function of the left endpoint. Thus take h_(j+1) as the first position for which the half-open interval contains at least 80 ones for all phases. This is earliest among all feasible next horizons, and starting each subsequent interval earlier can only help. Inductively no other choice of horizons can get more layers using the same all-phase/G=81 criterion and initial exact binary entry.

The old magnitude bound plus all new inputs <=81 bounds all future triangle cells. After 80 ones a height <=81 reaches a binary value and remains binary. The length of the edge at layer j is the old length plus j, so a horizon that exactly reaches the end of the current edge is allowed. Affine representatives are obtained by integrating with zero entering parity; the full kernel is still minimized away.

Length 1,481 (prime 12,421) is the last failed greedy certificate: it pays for seven layers, starts at depth 7, and its seventh greedy horizon is 1,284. Length 1,386 (prime 11,503) is the first success, with final horizon 1,388. The maximum final horizon over the 774 successes among the 2,207 short prefixes is 1,541, at prefix length 1,770 (prime 15,173).

## Replay
```js
const Q=2207,N=25000,u=new Uint8Array(N),p=[],E=new Int32Array(Q);
for(let i=2;i*i<N;i++)if(!u[i])for(let j=i*i;j<N;j+=i)u[j]=1;
for(let i=3;i<N&&p.length<=Q;i+=2)if(!u[i])p.push(i);
function c(C,k){
 const n=C.length;if(k===0)return C.reduce((s,v)=>s+v[0],0);
 if(k===n)return C.reduce((s,v)=>s+Math.min(...v),0);
 let h=n>>1,D=[];
 for(let i=0;i<h;i++){
   const [a,b]=C[i],[x,y]=C[i+h];
   D.push(k<=h?[a+x,b+y]:[Math.min(a+x,b+y),Math.min(a+y,b+x)]);
 }
 return c(D,k<=h?k:k-h);
}
let first=0,lastBad=0,n=0,max=0,fail=Array(8).fill(0);
for(let j=0;j<Q;j++){
 let y=(p[j+1]-p[j])/2,H=0;
 for(let i=0;i<=j;i++){let d=E[i];E[i]=y;if(y>1)H=i+1;y=Math.abs(y-d);}
 let q=new Uint8Array(E.slice(0,j+1)).map(x=>x&1),h=H,k=0;
 for(;k<8;k++){
  let L=1;while(L<k)L*=2;
  let C=Array.from({length:L},()=>[0,0]),end=-1;
  for(let i=h;i<q.length;i++){
   C[i%L][q[i]^1]++;if(c(C,k)>=80){end=i+1;break;}
  }
  if(end<0)break;h=end;
  let v=new Uint8Array(q.length+1);
  for(let i=1;i<v.length;i++)v[i]=v[i-1]^q[i-1];
  q=v;
 }
 if(k===8){n++;if(!first)first=j+1;max=Math.max(max,h);}
 else{lastBad=j+1;fail[k]++;}
}
if([first,lastBad,n,max,fail.join()].join("|")!=="1386|1481|774|1541|165,171,170,178,189,180,189,191")
 throw Error("census");
```

The boundary is sharp only for this sufficient criterion. The finite study supplies neither a true counterexample at a rejected prefix nor an infinite recharge estimate.

## A larger cap on the long prefixes

A separate full rolling replay keeps the initial horizon 160 but increases the eight fixed window widths from 256 to 288. It covers **1,046,113 prefixes of length at least 2,464**, with eight exact all-phase minima `103, 104, 100, 98, 94, 98, 97, 95`. Thus every one of those prefixes admits **95^8** hypothetical lists. The worst window is the fifth; its minimum 94 is attained at prime 2,334,949 (zero-based prefix index 171866). No larger cap is certified by these same fixed windows. This is a different trade-off from the 81^8 result on shorter prefixes.

To replay, use the pinned Shannon script cited above, replace `W=256` by `W=288`, and replace its expected minima by `103,104,100,98,94,98,97,95`; a 288-entry interval still places only 36 bits in each eight-bit accumulator lane. Comparing computed output with those constants was done on a fresh sieve, not inferred by scaling the old minima.
