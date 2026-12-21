# All four-for-three moves fail on the 109-prime row-238 bank

With the three small old phases fixed, **all 5,563,251 four-row deletions** from [Shannon's 109-prime bank](https://github.com/eliottcassidy2000/math/blob/1436eeb8247a950a5bcb06fe78124cc1eb88cbeb/research/shannon-gilbreath-row238-109-prime-three-for-two.md) leave at least **six** holes after the best three replacement classes. That exhausts the four-deletion neighborhood, including the heavy-private shells beyond [the earlier partial census](https://github.com/eliottcassidy2000/math/blob/43b57891d4a60a362d2407a565141ad539f8b0a0/research/nemenyi-gilbreath-row238-109-prime-local-exchange-barrier.md). Four freely repointed old singletons are insufficient. The floor is attained: omit 84 mod 409, delete any other three rows and restore those same three. The six holes are 1720, 1822, 2538, 2650, 3546, and 3666.

The replacement primes are uncapped, and a deleted prime may be reused at a different residue. This does not exclude 108 paid classes from another bank, a larger exchange, or moving any of 61, 71 and 809. It does not establish simultaneous primality of the marked sites.

## Exact search

Keep the 488 rigid-wheel holes not already handled by the three fixed old phases. For each hole, store the *exact* set of paid row names that originally cover it. A deletion exposes that hole iff this set is contained in the deletion. The precomputed buckets contain only sets of size at most four, because every larger set remains covered.

For each exposed pair u,v, every odd prime that covers both divides |v−u|/2 ≤2241. Build all legal multiple-hole classes from these pair incidences, rejecting a retained paid prime and every old prime. The other choices are singletons, each realizable by its own fresh prime beyond the window. Normalize each multiple-hole candidate to its actual mask on this deletion's hole set. A branch already having a union of size c and k more slots can add at most k times the largest remaining class size; a class adding at most one new hole can instead be replaced by a singleton, without any same-prime conflict. Preserve prime identities throughout.

For 5,405,040 of the deletions, even the sum of the three largest mask sizes (ignoring repeated names and overlap; pad with singleton sizes) cannot reach a five-hole remainder. The other 158,211 go through the mask-union check or its wide-mask fallback. No branch reaches a five-hole remainder. The six-hole witness above gives equality.

## Replay

Save the pinned Shannon arrays as JSON `data.json` with keys `Q,base,x,rigid,F,flex`, using its `x0` as `x`. Run this JavaScript in Node. It can take several minutes. The scan only asks whether a five-hole remainder is attainable; the separate direct witness proves the reported floor is attained.

```javascript
const solve = (D,start=0,end=109,min=6)=>{
const {Q,base,x,rigid,F,flex}=D;
const U=Array.from({length:2242},(_,j)=>2*j).filter(u=>!Q.includes(u)&&rigid.every(p=>(x+u)%p)&&flex.slice(0,3).every(([p,r])=>u%p!==r));
const N=F.length,L=U.length;
const P=Array.from({length:1120},(_,j)=>2*j+3).filter(p=>!base.includes(p)&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d));
const pf=new Map(F.map(([p,r],i)=>[p,i])), G=[],Mat=Array.from({length:L},()=>Array.from({length:L},()=>[]));
for(const p of P){const ok=new Set(Q.map(q=>q%p)), M=new Map;U.forEach((u,i)=>{const r=u%p;if(ok.has(r))return;if(!M.has(r))M.set(r,[]);M.get(r).push(i);});for(const [r,js] of M)if(js.length>=2){const id=G.length;G.push([p,r,pf.get(p)??-1]);for(let j=1;j<js.length;j++)for(let i=0;i<j;i++)Mat[js[i]][js[j]].push(id),Mat[js[j]][js[i]].push(id);}}
const X=Array.from({length:1},()=>[]),A=Array.from({length:N},()=>[]),B=Array.from({length:N*N},()=>[]),C=new Map,E=new Map;const key=(a,b,c)=>((a*N+b)*N+c),key4=(a,b,c,d)=>key(a,b,c)*N+d;
for(let i=0;i<L;i++){const t=[];for(let j=0;j<N;j++)if(U[i]%F[j][0]===F[j][1])t.push(j);if(t.length==0)X[0].push(i);else if(t.length==1)A[t[0]].push(i);else if(t.length==2)B[t[0]*N+t[1]].push(i);else if(t.length==3||t.length==4){const map=t.length==3?C:E,k=t.length==3?key(...t):key4(...t);if(!map.has(k))map.set(k,[]);map.get(k).push(i);}}
const H=new Int32Array(L), gLow=new Uint32Array(G.length),gHigh=new Uint32Array(G.length), stamps=new Int32Array(G.length),ids=new Int32Array(G.length),W=new Int32Array(G.length),nSize=new Int32Array(G.length),bins=Array.from({length:64},()=>[]);
const cnt=n=>{n-=((n>>>1)&0x55555555);n=(n&0x33333333)+((n>>>2)&0x33333333);return (((n+(n>>>4))&0xf0f0f0f)*0x1010101)>>>24;};
let seen=0, cheap=0, tails=new Int32Array(64),witness=null,checks=0;
for(let a=start;a<Math.min(N-3,end);a++)for(let b=a+1;b<N-2;b++)for(let c=b+1;c<N-1;c++){
let prefix=0;
for(const arr of [X[0],A[a],A[b],A[c],B[a*N+b],B[a*N+c],B[b*N+c],C.get(key(a,b,c))??[]]){H.set(arr,prefix);prefix+=arr.length;}
for(let d=c+1;d<N;d++){
 seen++;let h=prefix;
 for(const ar of [A[d],B[a*N+d],B[b*N+d],B[c*N+d],C.get(key(a,b,d)),C.get(key(a,c,d)),C.get(key(b,c,d)),E.get(key4(a,b,c,d))])if(ar){H.set(ar,h);h+=ar.length;}
 if(h>=64){
 const goal=h-min+1,opts=new Map, bit=Array.from({length:h},(_,j)=>1n<<BigInt(j));
 for(let j=1;j<h;j++)for(let i=0;i<j;i++)for(const id of Mat[H[i]][H[j]]){
  const f=G[id][2];if(f>=0&&f!==a&&f!==b&&f!==c&&f!==d)continue;
  opts.set(id,(opts.get(id)??0n)|bit[i]|bit[j]);}
 const pc=n=>{let s=0;for(;n;n&=n-1n)s++;return s;};
 const patches=[...opts].map(([id,m])=>[pc(m),id,m]).sort((a,b)=>b[0]-a[0]);
 const go=(s,k,m,picked)=>{const n=pc(m);if(n+k>=goal)return {n:n+k,picked};if(k)for(let j=s;j<patches.length;j++){const [size,id,w]=patches[j];if(n+k*size<goal)break;if(pc(w&~m)<2||picked.some(q=>G[q][0]===G[id][0]))continue;const r=go(j+1,k-1,m|w,[...picked,id]);if(r)return r;}return null;};
 const w=go(0,3,0n,[]); checks++;if(w){min=h-w.n;witness={dels:[a,b,c,d].map(j=>F[j]),opts:w.picked.map(j=>G[j].slice(0,2)),holes:Array.from(H.slice(0,h)).map(i=>U[i]),bound:min};if(min<=4)return {seen,cheap,checks,min,witness,stopped:true};}continue;
 }
 const goal=h-min+1; let m=0;
 for(let j=1;j<h;j++)for(let i=0;i<j;i++)for(const id of Mat[H[i]][H[j]]){
  const f=G[id][2];if(f>=0&&f!==a&&f!==b&&f!==c&&f!==d)continue;
  if(stamps[id]!==seen){stamps[id]=seen;gLow[id]=0;gHigh[id]=0;ids[m++]=id;}
  if(i<32)gLow[id]|=1<<i;else gHigh[id]|=1<<(i-32);
  if(j<32)gLow[id]|=1<<j;else gHigh[id]|=1<<(j-32);
 }
 let n1=1,n2=1,n3=1;
 for(let i=0;i<m;i++){const id=ids[i],z=cnt(gLow[id])+cnt(gHigh[id]);nSize[id]=z;if(z>=n1){n3=n2;n2=n1;n1=z;}else if(z>=n2){n3=n2;n2=z;}else if(z>=n3)n3=z;}
 if(n1+n2+n3<goal){cheap++;continue;}
 checks++;
 for(let k=2;k<=n1;k++)bins[k].length=0;
 for(let i=0;i<m;i++)bins[nSize[ids[i]]].push(ids[i]);
 let n=0;for(let k=n1;k>=2;k--)for(const id of bins[k])W[n++]=id;
 let best=3, sols=[];
 function rec(idx,k,l,r,used){
  const cov=cnt(l)+cnt(r);if(cov+k>best){best=cov+k;sols=used.slice();}
  if(k===0||best>=goal)return;
  for(let i=idx;i<n;i++){
   const id=W[i],p=G[id][0];
   if(cov+k*nSize[id]<=best || cov+k*nSize[id]<goal)break;
   if(used.some(j=>G[j][0]===p))continue;
   const a=l|gLow[id],b=r|gHigh[id],u=cnt(a)+cnt(b);
   if(u-cov<2)continue;
   used.push(id);rec(i+1,k-1,a,b,used);used.pop();
   if(best>=goal)return;
  }
 }
 rec(0,3,0,0,[]);
 if(best>=goal){witness={dels:[a,b,c,d].map(j=>F[j]),opts:sols.map(j=>G[j].slice(0,2)),holes:Array.from(H.slice(0,h)).map(i=>U[i]),bound:h-best};min=h-best;if(min<=4)return {seen,cheap,checks,min,witness,stopped:true};}
}
}
return {seen,cheap,checks,min,witness,stopped:false,U:L,G:G.length};
};
const result = solve(require("./data.json"));
console.log(result);
if (result.seen !== 5563251 || result.cheap !== 5405040 ||
    result.checks !== 158211 || result.min !== 6 || result.witness !== null)
  throw Error("four-for-three census differs");
```
