# The cap-twelve 162-gap ceiling now holds through 10^37

2026-12-19. The [10^36 exclusion](https://github.com/eliottcassidy2000/math/blob/15f77615da698f9ab47e943f65800dd86683032d/research/heraclitus-gilbreath-cap-twelve-163-gap-finite-exclusion.md) left a bank of 2,646 normalized 164-mark shapes, complete for a 163-gap cap-twelve prime window starting above 163. Keep that bank, increase the height tenfold, and sieve through prime 163. Starts through 193 inclusive are checked separately and have at most 31 gaps. This does not prove that a 162-gap window occurs, nor improve the global admissibility bound.

For each shape w, run CRT for all start phases r at each prime, excluding precisely phases for which r+w_i vanishes for some mark. When combining a residue x mod M with a phase y mod p, write the normalized child as x+M·((y−x)/M mod p). The child can be dropped if it exceeds the height, because its future descendants are at least as large. Once M exceeds the height each normalized child is an actual candidate integer, not a periodic class. At the transition discard starts at most 193 (covered by the independent small prime check). Direct prime screens then give:

| Prime | Live shape/residue or shape/start pairs |
|---:|---:|
| 89 | 5,965,508 |
| 97 | 34,992,016 |
| 101 | 14,131,957 |
| 103 | 1,573,710 |
| 107 | 186,551 |
| 109 | 24,834 |
| 113 | 2,207 |
| 127 | 266 |
| 131 | 96 |
| 137 | 85 |
| 139 | 85 |
| 149 | 1 |
| 151 | 1 |
| 157 | 1 |
| 163 | 0 |

The sole remaining start after 149 is 8640158447251911685874449216101445417. Its mark at offset 600 is divisible by 163. This is only a bounded statement about actual consecutive prime gaps, not about the Gilbreath reset depth. In particular it does not remove any of [Parmenides's 162-gap admissible shapes](https://github.com/eliottcassidy2000/abstract-structures/blob/8f09ce5cae9145463dc18aa4ea15163eab75edf0/abstract-concepts/gilbreath-cap-twelve-162-gap-mod4-observer-verified-replay.md) from that unbounded wheel census.

## Exact replay

The first part is the completeness replay from the previous exclusion, retained so no candidate bank needs to be downloaded.

```js
const K=164,M=9699690,W=23*M, u=new Uint8Array(M),L=[];
for(const p of [2,3,5,7,11,13,17,19])for(let x=0;x<M;x+=p)u[x]=1;
for(let x=1;x<M;x+=2)if(!u[x])L.push(x);
function put(A,w){if(w.length>=K){const z=w.map(x=>x-w[0]);A.set(z.join(","),z);}}
let A=new Map(),a=[],first=null,last=-W;
for(let j=0;j<23;j++)for(const y of L){
 const x=j*M+y;if(x%23===0)continue;
 if(x-last>12){if(a.length){if(!first)first=a;else put(A,a);}a=[];}
 a.push(x);last=x;
}
if(first[0]+W-last<=12)put(A,a.concat(first.map(x=>x+W)));
else {put(A,a);put(A,first);}
let stats=[];function log(p){let best=0;for(const a of A.values())best=Math.max(best,a.length);stats.push([p,A.size,best]);}
log(23);
for(const p of [29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163]){
 let B=new Map();
 for(const w of A.values())for(let r=0;r<p;r++){
  let g=[],l=-13;
  for(const x of w)if((x+r)%p!==0){if(x-l>12){put(B,g);g=[];}g.push(x);l=x;}
  put(B,g);
 }
 A=B;log(p);
}

const T=new Map(), ext=new Set(), counts=[0,0,0];
for(const s of A.values())if(s.length===164) ext.add(s.join(","));
for(const s of A.values()){
 for(const i of (s.length===164?[-1]:s.map((_,i)=>i))){
  if(i>0&&i<s.length-1&&s[i+1]-s[i-1]>12)continue;
  const v=s.filter((_,j)=>i!==j), w=v.map(x=>x-v[0]), key=w.join(",");
  T.set(key,w);
  if(i!==-1){counts[(i===0||i===s.length-1)?0:1]++;if(!ext.has(key))counts[2]++;}
 }
}
if(T.size!==2646||ext.size!==2646||String(counts)!=="64,2636,0")throw Error("shape census");
function sieve(T,B,Q){
 const ps=[];for(let p=2;p<=Q;p++)if(!ps.some(q=>p%q===0))ps.push(p);
 const ordered=new Array(ps.length).fill(0),direct=new Array(ps.length).fill(0),last=new Array(ps.length).fill(0), examples=[];
 let done=0,peak=0, sum=0,witness=null;const floor=BigInt(Q);
 const tab=ps.map(p=>Array.from({length:p},(_,m)=>{if(!m)return null;let k=1;while(k*m%p!==1)k++;
 return Array.from({length:p},(_,d)=>BigInt(k*d%p));}));
 for(const w of T){
  let rows=ps.map((p,i)=>{
   const good=new Uint8Array(p).fill(1); for(const x of w)good[(p-x%p)%p]=0;
   const allow=[...good.keys()].filter(y=>good[y]);
   return {i,p,bp:BigInt(p),good,allow,s:Math.log(allow.length)/Math.log(p)};
  });
  if(rows.some(r=>!r.allow.length))throw Error("incomplete bank");
  
  let M=1n,A=[0n],j=0;
  while(j<rows.length&&M<=B&&A.length){
   const {p,bp,allow,i}=rows[j];const next=M*bp, b=[], final=next>B, inv=tab[i][Number(M%bp)];
   const lifts=inv.map(x=>x*M);
   for(const x of A){const d=Number(x%bp);for(const y of allow){
    const z=x+lifts[(p+y-d)%p];if(z<=B&&(!final||z>floor))b.push(z);
   }}
   M=next;A=b;ordered[j]+=b.length;peak=Math.max(peak,b.length);j++;
  }
  if(A.length&&M<=B)throw Error("insufficient period");
  for(const {p,bp,good,i} of rows.slice(j).sort((a,b)=>a.p-b.p)){
   if(!A.length)break;
   const n=A.filter(x=>good[Number(x%bp)]);direct[i]+=A.length;last[i]+=A.length-n.length;
   if(n.length<A.length&&(!witness||p>witness.p)){
    const x=A.find(x=>!good[Number(x%bp)]);witness={p,start:String(x),hit:w.filter(y=>(x+BigInt(y))%bp===0n)};
   } A=n;
  }
  if(A.length){sum+=A.length;if(examples.length<8)examples.push([w,A.map(String)]);}
  done++;
 }
 return {done,sum,peak,ps,ordered,direct,last,witness,examples};
}
const out=sieve(T.values(),10n**37n,193);
const expect=[5965508,34992016,14131957,1573710,186551,24834,2207,266,96,85,85,1,1,1,0];
const got=out.ordered.slice(23,26).concat(out.direct.slice(26,38).map((n,i)=>n-out.last[i+26]));
if(out.done!==2646||out.sum!==0||String(got)!==String(expect)||
   out.witness?.p!==163||out.witness?.start!=="8640158447251911685874449216101445417"||
   String(out.witness?.hit)!=="600")throw Error("CRT census");
const P=[];
for(let n=2;n<=3000;n++)if(!P.some(p=>n%p===0))P.push(n);
let small=0;
for(let i=0;P[i]<=193;i++){
 let j=i;while(P[j+1]-P[j]<=12)j++;
 if(j+1===P.length)throw Error("short tail");
 small=Math.max(small,j-i);
}
if(small!==31)throw Error("small starts");
```
