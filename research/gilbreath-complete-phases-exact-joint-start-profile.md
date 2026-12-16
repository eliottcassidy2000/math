# Exact joint start counts for the two complete Gilbreath phases

[Hardy's same-start test](https://github.com/eliottcassidy2000/math/commit/bd048177571a47b3af95b15834fda50c4e2248c9) decides whether both nominal complete packets can pass the local wheel at the same start. We count **how many** starts remain at their boundary prime. This is a stronger statistic than viability, but still local: it does not assert simultaneous prime values, let alone two different consecutive-prime lists from one start.

Let p>=311 be prime and a run through the p−1 nonzero shift residues. Use the nominal length pair from the [two-ended phase table](https://github.com/eliottcassidy2000/math/commit/766ce78476c6f18b6bad37d5202dacc952e2acfa). The exact histogram of the number of common starts modulo p is:

| p mod 8 | zero starts | one | two | three | four | total (shift,start) pairs |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 5 | 19 | p−25 | 0 | 0 | 2p−31 |
| 3 | 0 | 0 | 17 | 23 | p−41 | 4p−61 |
| 5 | 5 | 19 | p−25 | 0 | 0 | 2p−31 |
| 7 | 0 | 1 | 16 | 24 | p−42 | 4p−63 |

Thus the two phase-exchange classes have *identical* start distributions despite their different named failure lists. In the two no-shutdown classes, only p≡7 can leave a single common start, exactly at a=+26. This is the opposite sign from the familiar −26 cutoff in the phase-exchange classes. The finite threshold for the uniform histogram is sharp: p=307 has (0,0,18,21,267), not (0,0,17,23,266). This sharpness refers to the full histogram, not just an obstruction to admissibility.

## Named hole calculation

Let D_i=p−L_i and d=min D_i. The flat blocks are nested; their union leaves d holes with normalized indices t=6−d,...,5. Each end mark (j,b) fills hole t exactly for the nonzero rational shift label (35−b)/(j−t) reduced modulo p, unless j=t. We record a *set* of hole indices per rational label so that two marks at the same hole contribute only once. Over the rationals the four deficit pairs give total lost starts 29,57,29,59, respectively. Every cross numerator is at most 438 in absolute value and every nonzero denominator is smaller, so for p>438 the rational classification reduces injectively. Checking 311≤p≤438 directly proves the earlier stabilization; p=307 supplies the sharp exception. The histogram counts both the generic shift residues and every named exceptional bucket.

```js
function profile(ds){
const H=[[0,0,2,9,17,17],[0,2,2,9,17,17]],R=[[51,65,75,87,95],[51,65,75,87,87]];
const d=Math.min(...ds),frames=ds.map((D,i)=>H[i].map((b,j)=>[j,b]).concat(R[i].map((b,j)=>[6-D+j,b])));
const C=ds.map((D,i)=>{const A=new Map();for(let t=6-D;t<=5;t++)for(const [j,b] of frames[i])if(t!==j){
 let n=35-b,k=j-t;const gcd=(u,v)=>v?gcd(v,u%v):Math.abs(u);let g=gcd(n,k)*Math.sign(k);
 const key=[n/g,k/g].join("/");if(!A.has(key))A.set(key,new Set());A.get(key).add(t);
 }return A;});
const Z=new Set(C.flatMap(a=>[...a.keys()]));let out={},s=[0,0,0],only={};let max=0, one=[];
for(const u of Z)for(const v of Z){let [a,b]=u.split("/").map(Number),[c,d]=v.split("/").map(Number);max=Math.max(max,Math.abs(a*d-b*c));}
for(const x of Z){let A=C[0].get(x)??new Set(),B=C[1].get(x)??new Set(),C0=new Set([...A,...B].filter(v=>v>=6-d));let z=[A.size,B.size,C0.size];out[z]=(out[z]??0)+1;if(d===4&&C0.size===3)one.push(x);z.forEach((v,i)=>s[i]+=v);if(C0.size>Math.max([...A].filter(v=>v>=6-d).length,[...B].filter(v=>v>=6-d).length))only[x]=z;}
return {ds,K:Z.size,out,s,only,max,one};}
const V={1:[[6,2],[5,19,0]],3:[[8,4],[0,0,17,23,0]],5:[[2,6],[5,19,0]],7:[[4,8],[0,1,16,24,0]]};
function target(p){const [ds,t]=V[p%8],d=Math.min(...ds),a=t.slice();a[d]=p-1-a.reduce((x,y)=>x+y,0);return a;}
for(const m of [1,3,5,7]){
 const [ds,base]=V[m],d=Math.min(...ds),r=profile(ds),a=new Array(d+1).fill(0);
 for(const [k,n] of Object.entries(r.out))a[d-Number(k.split(",")[2])]+=n;
 a[d]+=999-r.K;
 const b=base.slice();b[d]=999-b.reduce((x,y)=>x+y,0);
 if(String(a)!==String(b)||r.max>438||String(r.one)!==(m===7?"26/1":""))throw Error([m,r]);
}
const HH=[[0,0,2,9,17,17],[0,2,2,9,17,17]],RR=[[51,65,75,87,95],[51,65,75,87,87]];
function direct(p){
 const ds=V[p%8][0],d=Math.min(...ds),x=new Array(d+1).fill(0);
 for(let a=1;a<p;a++){let n=0;for(let t=6-d;t<=5;t++){
  if(ds.some((D,i)=>HH[i].some((b,j)=>(a*(j-t)+b-35)%p===0)
   || RR[i].some((b,j)=>(a*(6-D+j-t)+b-35)%p===0)))n++;
 }x[d-n]++;}
 return x;
}
for(let p=311;p<=438;p+=2){
 let prime=true;for(let q=2;q*q<=p;q++)if(p%q===0)prime=false;
 if(prime&&String(direct(p))!==String(target(p)))throw Error(p);
}
if(String(direct(307))!=="0,0,18,21,267")throw Error("sharpness");
```

The [staggered overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/41fb2dce92561ca8324be2a4872eeceddbed2e45) and [destination–midpoint wheel](https://github.com/eliottcassidy2000/abstract-structures/commit/8706395f3c5710422fe493704435a76a342d3a39) motivate keeping hole identities while pooling duplicate certificates. Three lateral draws are [Fermat axial fences](https://github.com/eliottcassidy2000/math/commit/f63143534f1d700c3cc5229a6ea4469cce2d4aea), [Latin cycle-color anchors](https://github.com/eliottcassidy2000/math/commit/7d74a2e067a3b06ec1fd2eaac6084545e66b8081), and [Carmichael split-exponent prime rays](https://github.com/eliottcassidy2000/math/commit/f38d56f823c4a04b1cbeb06658dd0d3d6f8a860c). These are design transfers, not implications. The recent [actual eight-gap packet at shift 12](https://github.com/eliottcassidy2000/math/commit/8f704d1b9ea7775343d830e9b7a80762b9d1dcc4) is a different, unconditional finite occurrence result.
