# The first four low-digit failures of the leading-path certificate

In the [exact ancestry-path toll formula](https://github.com/eliottcassidy2000/math/blob/0ce9d5dcb2f2e2ef59b4deb8e63a9835d5b2f821/research/littlewood-gilbreath-leading-path-tolls-and-sharp-four-read-collar.md), replace a sibling's integer toll a by only its lowest b binary digits, i.e. the nonnegative residue modulo 2^b. This is always a lower toll and hence gives an upper bound on the normalized leading cell. Use normalized top entries consecutive-prime half-gaps minus one, starting at prime 3, and test whether the bound is at most one.

Here is the exact census through prime endpoint 150,000 (13,846 nonempty odd-prime gap prefixes):

| Known low bits per toll | First failing prime endpoint | Number of failed bounds | Largest upper bound |
|---:|---:|---:|---:|
| 1 | 281 | 13,789 | 31 |
| 2 | 607 | 13,705 | 19 |
| 3 | 6,277 | 10,520 | 11 |
| 4 | 20,509 | 868 | 5 |
| 5 | none in range | 0 | 1 |

The exact normalized apex is zero at all four first failures; the residue-only bound is two. Thus these are failures of the observer, not of Gilbreath. Five is the least *uniform* digit count within this model and finite range.

In contrast to the four necessary exact reads at the original parity failure, the first failures at two, three and four digits each need only one exact toll. The following are the **complete** lists of one-read repairs, with (depth, column, value), zero-based:

    b=2, endpoint    607: (3,60,4), (2,60,4), (1,60,5), (0,59,4)
    b=3, endpoint  6,277: (4,423,8), (3,424,9)
    b=4, endpoint 20,509: (1,1227,16)

Each listed read brings the bound to zero, and no other single toll does. The sources along one maximizing path in these cases start at columns 60, 427, and 1229 respectively. This is a first-failure census, not an assertion that subsequent prefixes can all be repaired by one read.

## Replay

The value recurrence is just the longest path with the chosen lower tolls. For a one-read lower certificate, find one attaining path in the residue-only calculation, preferring fewer unpaid tolls at ties. Any successful one-read repair must hit an unpaid toll along *that* path. Trying those candidates is exhaustive. The path is not assumed to be unique.

```js
function primes(N){
 const Z=new Uint8Array(N+1),p=[];
 for(let i=2;i*i<=N;i++)if(!Z[i])for(let j=i*i;j<=N;j+=i)Z[j]=1;
 for(let i=3;i<=N;i+=2)if(!Z[i])p.push(i);return p;
}
const gaps=p=>Int16Array.from(p.slice(1).map((v,i)=>(v-p[i])/2-1));
function census(N){
 const p=primes(N),G=gaps(p),F=Array.from({length:5},()=>G.slice());
 const first=[],count=[0,0,0,0,0],max=[1,1,1,1,1];
 for(let r=0;r<G.length;r++){
  const len=G.length-r;
  for(let b=0;b<5;b++){
   const u=F[b][0];if(u>1){count[b]++;if(!first[b])first[b]=[p[r+1],u,G[0]];}
   max[b]=Math.max(max[b],u);
   const f=F[b],m=(2<<b)-1;
   for(let i=0;i<len-1;i++)f[i]=Math.max(f[i]-(G[i+1]&m),f[i+1]-(G[i]&m));
  }
  for(let i=0;i<len-1;i++)G[i]=Math.abs(G[i]-G[i+1]);
 }
 return [first,count,max];
}
function side(P,b){
 const w=[gaps(primes(P))],n=w[0].length,m=(1<<b)-1;
 for(let r=1;r<n;r++){
  const a=w.at(-1);w.push(Int16Array.from(a.slice(1),(v,i)=>Math.abs(v-a[i])));
 }
 function test(exact=-1,trace=false){
  const f=w[0].slice(),d=new Uint16Array(n),C=trace?new Uint8Array(n*n):null;
  for(let r=0;r<n-1;r++)for(let j=0;j<n-r-1;j++){
   const u=w[r][j+1],v=w[r][j],k=r*n+j;
   const l=f[j]-(exact===k+1?u:u&m),h=f[j+1]-(exact===k?v:v&m);
   if(!trace){f[j]=Math.max(l,h);continue;}
   const dl=d[j]+(u>m),dh=d[j+1]+(v>m);
   if(l>h||l===h&&dl<dh){f[j]=l;d[j]=dl;}else{f[j]=h;d[j]=dh;C[k]=1;}
  }
  if(!trace)return f[0];const unpaid=[];let j=0;
  for(let r=n-2;r>=0;r--){
   const a=C[r*n+j],k=j+1-a;
   if(w[r][k]>m)unpaid.push([r,k,w[r][k]]);
   j+=a;
  }
  return [f[0],unpaid,j];
 }
 const [B,U,src]=test(-1,true);
 if(B!==2||w.at(-1)[0]!==0)throw Error("first obstruction");
 return [src,U.filter(([r,j])=>test(r*n+j)<=1)];
}
const [first,count,max]=census(150000);
if(first.map(v=>v[0]).join()!=="281,607,6277,20509"||
   count.join()!=="13789,13705,10520,868,0"||max.join()!=="31,19,11,5,1")
  throw Error("census");
for(const [P,b] of [[607,2],[6277,3],[20509,4]])console.log(side(P,b));
```

This compares three genuinely different restrictions: a [permanent bit budget on a right edge](https://github.com/eliottcassidy2000/math/blob/401ea0161e313fb06e56e8e5883113570c5208dd/research/gilbreath-prime2-every-later-edge-2048-parity-budget.md) counts trusted mass on one edge; the [four-read collar](https://github.com/eliottcassidy2000/math/blob/0ce9d5dcb2f2e2ef59b4deb8e63a9835d5b2f821/research/littlewood-gilbreath-leading-path-tolls-and-sharp-four-read-collar.md) separates all competing paths using individual integer tolls; and the [calibrated 37-clock sidecar](https://github.com/eliottcassidy2000/math/blob/ea09b1de99ef6bf00d1091b6872e5c4b3143c732/research/weil-period37-perfect-sheet-gauge-fault-distance-and-vertex-sidecar.md) prices a separate supplement after a coarse observation. None implies a uniform bound on the number of digits needed for all actual primes.
