# At most 161 cap-twelve gaps for starts through 10^33

2026-12-19. This is a finite bound on runs of actual consecutive primes, not a Gilbreath-convergence bound. It is complementary to the bound of [162 gaps through 10^37](https://github.com/eliottcassidy2000/math/blob/fac9c680bae74b73bb3a39f501ac00569675fe08/research/heraclitus-gilbreath-cap-twelve-163-gap-height-10e37.md), and does not show that 161 gaps occur.

I used [Parmenides's 107,168 normalized shapes](https://github.com/eliottcassidy2000/abstract-structures/blob/8f09ce5cae9145463dc18aa4ea15163eab75edf0/abstract-concepts/gilbreath-cap-twelve-162-gap-mod4-observer-verified-replay.md), rebuilding the census with half-gap strings. The original wheel is cyclic through 23; at each later prime through 163 independently try all new start phases and split at gaps exceeding twelve. A run of exactly 163 marks may only survive in full, so test it against all remaining wheel primes immediately. At the end, allow up to two omissions from maximal runs of 163–165 marks whenever the cap persists. The final normalized run counts are 107,168, 2,646 and 32 respectively. The union after omissions has 107,168 shapes. Completeness follows because adding back all intervening wheel survivors to a consecutive-prime window can only shorten its gaps.

Use CRT on each shape to enumerate the start phases not divisible at any mark. The minimal nonnegative representative never decreases as new primes are introduced, so prune above 10^33. Through 83 these are bounded CRT residues; at 89 the modulus is larger than the height, and subsequent screens test the actual candidates. Starts at most 193 are excluded from that candidate stage and have at most 31 gaps by direct trial division. The counts are pairs of a shape and a bounded residue or integer, not necessarily distinct integers.

| Last prime | Pairs |
|---:|---:|
| 83 | 42,085,944 |
| 89 | 13,674,460 |
| 97 | 881,643 |
| 101 | 94,079 |
| 103 | 7,526 |
| 107 | 4,055 |
| 109 | 18 |
| 113 | 2 |
| 127 | 1 |
| 131 | 0 |

The sole pair after 127 has start 537938937047636340143877311441617. Its marks at offsets 90 and 352 both vanish modulo 131. Thus the 162-gap wheel bank remains admissible, but no such shape can be a prime window within the stated height.

## Exact JavaScript replay

The wheel portion is adapted from the linked observer replay; it uses digits 1–6 for twice their integer value as a physical gap. This keeps normalized words compact; CRT always uses the decoded offsets.

```js
function wheel(){
const K=163,M=9699690,W=23*M,u=new Uint8Array(M),L=[];
for(const p of [2,3,5,7,11,13,17,19])for(let x=0;x<M;x+=p)u[x]=1;
for(let x=1;x<M;x+=2)if(!u[x])L.push(x);
function put(A,w){if(w.length>=K){
 let key="";for(let i=1;i<w.length;i++)key+=String.fromCharCode(48+((w[i]-w[i-1])>>1));A.add(key);
}}
function decode(key){let w=[0],x=0;for(let i=0;i<key.length;i++){x+=2*(key.charCodeAt(i)-48);w.push(x);}return w;}
let A=new Set(),a=[],first=null,last=-W;
for(let j=0;j<23;j++)for(const y of L){
 const x=j*M+y;if(x%23===0)continue;
 if(x-last>12){if(a.length){if(!first)first=a;else put(A,a);}a=[];}
 a.push(x);last=x;
}
if(first[0]+W-last<=12)put(A,a.concat(first.map(x=>x+W)));
else {put(A,a);put(A,first);}
const terminal=new Set(),stats=[[23,A.size]];
const ps=[29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163];
for(const [pi,p] of ps.entries()){
 let B=new Set();const dead=new Uint8Array(p),cnt=new Uint16Array(p), res=new Uint8Array(2140);
 for(const key of A){
 const w=decode(key);
 if(w.length===K){
  if(!terminal.has(key)&&ps.slice(pi).every(q=>{
    const used=new Uint8Array(q);let n=0;for(const x of w){const r=x%q;if(!used[r]){used[r]=1;if(++n===q)return false;}}return true;
  }))terminal.add(key);
  continue;
 }
 dead.fill(0);cnt.fill(0);
 for(let j=0;j<w.length;j++){const r=(p-w[j]%p)%p;res[j]=r;if(++cnt[r]>w.length-K)dead[r]=1;if(j>=w.length-K&&j<K&&j>0&&j+1<w.length&&w[j+1]-w[j-1]>12)dead[r]=1;}
 let unchanged=false;
 for(let r=0;r<p;r++){
  if(dead[r])continue;
  if(!cnt[r]){if(!unchanged){B.add(key);unchanged=true;}continue;}
  let g=[],l=-13;
  for(let i=0;i<w.length;i++)if(res[i]!==r){const x=w[i];if(x-l>12){put(B,g);g=[];}g.push(x);l=x;}
  put(B,g);
 }
 }
 A=B;stats.push([p,A.size,terminal.size]);
}
for(const key of terminal)A.add(key);
let T=new Set(),runs={};
for(const key of A){
 const w=decode(key);
 runs[w.length]=(runs[w.length]??0)+1;
 const D=w.length-K;
 if(D>2)throw Error(w.length);
 if(!D){T.add(key);continue;}
 const mark=(i,j)=>{const z=w.filter((_,h)=>h!==i&&h!==j);
 if(z.some((x,k)=>k&&x-z[k-1]>12))return;put(T,z);};
 for(let i=0;i<w.length;i++){
 if(D===1)mark(i,-1);else for(let j=i+1;j<w.length;j++)mark(i,j);}
}
return {T,runs,stats,decode};
}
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
const w=wheel();
if(w.T.size!==107168||String(Object.values(w.runs))!=="107168,2646,32")throw Error("shape census");
function* shapes(){for(const key of w.T)yield w.decode(key);}
const out=sieve(shapes(),10n**33n,193);
const got=out.ordered.slice(22,24).concat(out.direct.slice(24,32).map((n,i)=>n-out.last[i+24]));
if(out.sum!==0||out.done!==107168||String(got)!=="42085944,13674460,881643,94079,7526,4055,18,2,1,0"||
   out.witness?.p!==131||out.witness?.start!=="537938937047636340143877311441617"||
   String(out.witness?.hit)!=="90,352")throw Error("CRT census");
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
