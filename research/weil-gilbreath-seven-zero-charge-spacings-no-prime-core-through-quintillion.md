# The seven-spacing Gilbreath burst has no prime core through 10^18

[Euclid's zero-charge packing](https://github.com/eliottcassidy2000/abstract-structures/blob/9c63e23b57feda8384cfc4231b8d7f972b8acd17/abstract-concepts/gilbreath-depth-five-seven-zero-charge-spacings.md) fixes first hits at positive depth five with ordinary gap cap 14, and no budget on how many gaps exceed 8. Seven spacings of zero excess are the admissible maximum. [Riemann's classification](https://github.com/eliottcassidy2000/math/blob/4df777bfa3d6131ba191895afecce6b0584a365b/research/riemann-gilbreath-seven-spacing-burst-rigid-core.md) finds four words and excludes all through 10^15. Here I independently replay that classification and exclude their **33 common required primes through 10^18**, without using either endpoint or requiring the primes to be consecutive.

All four words have first-hit columns (0,3,8,12,15,20,24,28). They have the same 32 interior half-gaps,
```
4 6 2 3 4 3 2 6 7 5 1 6 5 3 7 6 5 4 3 6 5 7 3 2 3 1 5 6 7 6 5 6
```
with the first half-gap in {3,5} and the last in {1,3}. Their spans are 296, 300, 300, 304. The start of the shared interior word lies in classes 338 or 863 modulo 1155, since shifting to that interior adds either 6 or 10 to the respective full-word start. Including oddness gives classes 1493 and 863 modulo 2310.

## Finite prime exclusion

The required interior offsets range from 0 to 288. Lift the two known start classes through the primes 13 to 37; this gives **6,930 classes mod 7,420,738,134,810**. Write each start as v+Mt. Instead of forming a huge product for the remaining primes, translate each residue test to the quotient variable t using the marked v. Lifting t through 41,43,47 leaves **26,611,493** trials with last interior position ≤10^18. The remaining primes through 199 leave **460** starts. At each one, at least one necessary site has a base-two strong compositeness witness, checked by exact BigInt arithmetic. The strong test is used only to certify that a failing number is composite. Starts at most 199 are also checked independently by trial division. The last-position filter applies to the interior, so it excludes any of the four full words whose final prime is at most 10^18.

The conclusion is stronger than four separate endpoint screens at that ceiling: even relaxing both end gaps and permitting arbitrary interlopers, those 33 interior offsets never all hit primes. It remains a finite statement; admissibility gives no unconditional existence at larger translations and this is not the prime-2 wall.

## Replay

The graph check uses the published six-gap first-hit states. Each extension is either (4) or (3,5), keeps the actual marked overlap and the same residue modulo 1155, and adds exactly four prime indices per unit of block weight. Stop at index 28. The full union has 35 sites, so checking 13 through 31 in addition to the base wheel is enough for mathematical admissibility. Recheck first hits at every intermediate index so the named marks are successive. There are eight oriented word/start pairs and no extra marks. The second function runs the common-core exclusion independently of the first; the assertions match the classification and the core start classes.

Three archive mechanisms feed the proof: [same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) keeps the shifted prime address at the beginning of the interior; [shared witness gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) applies one set of prime constraints to the common interior rather than testing each shorter cone separately; [local update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) separates the state join, which proves admissible combinatorics, from the independent compositeness certificate.

```js
const H=[];
function gen(w,e){
  const i=w.length;
  if(i===6){H.push(w);return;}
  for(let h=1;h<=7;h++){
    const f=[h];
    for(let j=1;j<=i;j++)f[j]=Math.abs(e[j-1]-f[j-1]);
    if(i>0&&(i===5?f[i]<2:f[i]>1))continue;
    gen([...w,h],f);
  }
}
gen([],[]);
const J={3:new Map(),4:new Map(),5:new Map()};
for(let s=0;s<H.length;s++)for(let t=0;t<H.length;t++)
 for(const k of [3,4,5])if(H[s].slice(k).every((x,i)=>x===H[t][i])){
   if(!J[k].has(s))J[k].set(s,[]);
   J[k].get(s).push([t,H[t].slice(6-k)]);
 }
const offsets=w=>w.reduce((a,h)=>(a.push(a.at(-1)+2*h),a),[0]);
function census(){
 const P=[3,5,7,11],W=1155,U=Array.from({length:W},(_,x)=>P.every(p=>x%p));
 const A=new Map(),all=new Map(),counts={paths:0,accepted:0,withExtra:0};
 function add(s,t,l,w,mid){
   const O=offsets(w);
   if(P.some(p=>new Set(O.map(o=>o%p)).size===p))return;
   for(let x=0;x<W;x++)if(U[x]&&O.every(h=>U[(x+h)%W])){
     const u=s*W+x,v=t*W+(x+O[l])%W;
     if(!A.has(u))A.set(u,[]);
     A.get(u).push([v,l,w.slice(6),mid]);
   }
 }
 for(let s=0;s<H.length;s++){
   for(const [t,b] of J[4].get(s)??[])add(s,t,4,[...H[s],...b],null);
   for(const [t,b] of J[3].get(s)??[])for(const [u,c] of J[5].get(t)??[])
     add(s,u,8,[...H[s],...b,...c],3);
 }
 const tests=[13,17,19,23,29,31],Hkeys=new Set(H.map(x=>x.join(",")));
 function go(v,w,idx,z,L){
   const n=idx.at(-1);
   if(n===28){
     counts.paths++;
     const O=offsets(w);
     if(tests.some(p=>new Set(O.map(t=>t%p)).size===p))return;
     counts.accepted++;
     const actual=[];for(let i=0;i<=28;i++)if(Hkeys.has(w.slice(i,i+6).join(",")))actual.push(i);
     if(String(actual)!==String(idx)){counts.withExtra++;return;}
     const k=w.join(","),it=all.get(k)??{w,idx,starts:[],span:O.at(-1)};
     it.starts.push(z);all.set(k,it);
     return;
   }
   for(const [v2,l,next,mid] of A.get(v)??[]){
    if(n+l>28)continue;
    go(v2,[...w,...next],mid?[...idx,n+mid,n+l]:[...idx,n+l],z,L+1);
   }
 }
 for(const v of A.keys())go(v,H[Math.floor(v/W)],[0],v%W,0);
 return {counts,all:[...all.values()].sort((a,b)=>a.span-b.span)};
}

function coreSearch(X){
const off=[0,8,20,24,30,38,44,48,60,74,84,86,98,108,114,128,140,150,158,164,176,186,200,206,210,216,218,228,240,254,266,276,288];
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1};
const ps=Array.from({length:198},(_,i)=>2+i).filter(prime);
const rows=ps.map(p=>{const D=new Uint8Array(p).fill(1);for(const a of off)D[(p-a%p)%p]=0;return [p,D]});
let M=2310,V=[1493,863];
for(const [p,D] of rows.filter(x=>x[0]>=13&&x[0]<=37)){
 const next=[];for(const v of V)for(let j=0;j<p;j++){const z=v+j*M;if(D[z%p])next.push(z);}V=next;M*=p;
}
const T=BigInt(M),B=X-288n,remaining=rows.filter(([p])=>p>=41),lead=remaining.slice(0,3),tail=remaining.slice(3);
const pOf = (v,[p,D])=>{
 const vm=v%p,mm=M%p,mask=new Uint8Array(p);
 for(let t=0;t<p;t++)mask[t]=D[(vm+mm*t)%p];
 return [p,mask];
};
function mr(N){
 let d=N-1n,j=0,a=2n,w=1n;while(!(d&1n)){d>>=1n;j++;}for(;d;d>>=1n,a=a*a%N)if(d&1n)w=w*a%N;
 if(w===1n||w===N-1n)return true;while(--j){w=w*w%N;if(w===N-1n)return true;}return false;
}
const pass=[],small=[];let checked=0,fail=0;
for(let z=3;z<=199;z+=2)if(off.every(o=>prime(z+o)))small.push(z);
for(const v of V){
 if(BigInt(v)>B)continue;
 const tmax=Number((B-BigInt(v))/T),H=tail.map(r=>pOf(v,r));
 let Q=1,W=[0];
 for(const [p,D] of lead.map(r=>pOf(v,r))){
   const next=[];for(const w of W)for(let j=0;j<p;j++){const z=w+j*Q;if(z<=tmax&&D[z%p])next.push(z);}W=next;Q*=p;
 }
 outer:for(const t0 of W)for(let t=t0;t<=tmax;t+=Q){
   checked++;
   for(const [p,D] of H)if(!D[t%p])continue outer;
   const z=BigInt(v)+T*BigInt(t);
   if(z<=197n)continue;
   if(off.every(o=>mr(z+BigInt(o))))pass.push(String(z));else fail++;
 }
}
return {M,classes:V.length,checked,fail,pass,small};
}
const C=census();
if(C.counts.paths!==8||C.counts.accepted!==8||C.counts.withExtra||C.all.length!==4
 ||String(C.all.map(x=>x.span))!=="296,300,300,304")throw Error("census");
const interior=C.all[0].w.slice(1,-1);
const residues=new Set();
for(const {w,starts} of C.all){
 if(String(w.slice(1,-1))!==String(interior))throw Error("core not shared");
 for(const z of starts)residues.add((z+2*w[0])%1155);
}
if(String([...residues].sort((a,b)=>a-b))!=="338,863")throw Error("bad residues");
const result=coreSearch(10n**18n);
if(result.M!==7420738134810||result.classes!==6930||result.checked!==26611493
 ||result.fail!==460||result.pass.length||result.small.length)throw Error(JSON.stringify(result));
```
