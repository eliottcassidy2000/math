# Five measured rows give the exact off-wall reset at depth 90

On the 8,192-source finite Gilbreath panel, retaining positivity, cap 36, source residues mod 8 and **only five** measured off-wall residue rows suffices to force the whole off-wall part of row **90** to be binary. This needs no extra raw bits, no primality predicates and no arithmetic query. The depth is sharp for this bulk input model: [Littlewood's explicit full-tape witness](https://github.com/eliottcassidy2000/math/blob/9569990d39bded9775f94126bebc0fb82b2453fd/research/littlewood-gilbreath-five-row-reset-obstruction-depth-89.md) gives a 2 at depth 89 and even passes the threshold below.

For the wall itself, use one comparison at cut 45, “is the endpoint below 212?” The true endpoint is 211. This extends [the cut-45 startup](https://github.com/eliottcassidy2000/math/blob/c238c816f703e5f9087fff57686ea0e428654f85/research/littlewood-gilbreath-five-color-row-threshold-at-45.md) through depth 100, in particular through depth 90. Combining the scans gives a binary row at 90, so XOR certifies the rest of the 8,192-source panel using **five color rows, one threshold and no sidecar bits**. It remains a measured finite certificate, not a proof of the infinite conjecture.

## Why the smaller state screen is exact

The observed colors live at depths at most five, and future observations depend only on the six lowest slots of the current right diagonal. Build the graph of those shallow states from the actual start, then mark the states that can reach the end. In the second scan preserve the deep diagonal, but allow only transitions whose six-slot projection has a full suffix. This pruning is exact: the low slots evolve autonomously and an admissible shallow suffix can always be replayed on that same full diagonal. In particular the hot cells tested belong to complete tapes, not merely to short-prefix survivors.

The replay uses 1,217 shallow states at peak and 790,346 deep states at peak. The first hot append for depth 89 is 380 in this scan, consistent with the explicit witness at column 290. No hot depth-90 cell occurs at any append past the wall.

## Wall through depth 100 (JavaScript)

```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=100, P=[3,5,7], actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};

let data=[],live=new Map([["", {d:[],p:3,bad:false}]]),peak=1,counts=[];
for(let n=1;n<=101;n++){
 data=step(data,actual[n-1]);const next=new Map();
 for(const {d,p,bad} of live.values())for(let u=data[0]%8||8;u<=36;u+=8){
  const q=p+2*u;if(n<=45&&q>=212)continue;
  const f=step(d,u);if(f.some((v,j)=>j&&j<=5&&n!==j+1&&((v^data[j])&7)))continue;
  const w=bad||f.at(-1)>1;
  const k=String.fromCharCode(...f)+(w?"!":"");
  const prev=next.get(k);
  if(!prev||prev.p>q)next.set(k,{d:f,p:n>=45?0:q,bad:w});
 }
 live=next;peak=Math.max(peak,live.size);
 if(n>=87)counts.push([n,Array.from(live.values()).filter(x=>x.bad).length]);
}
if(counts.some(r=>r[1]!==0)||peak!==3173)throw Error('bad startup');
console.log({peak,counts});
```

## Whole-panel off-wall scan (JavaScript)

```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=100, P=[3,5,7], actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};

const H=5, maxDepth=100, baseD=H+1;
const Dactual=[[]], A=[];for(let n=1;n<=N;n++){Dactual[n]=step(Dactual[n-1],actual[n-1]);A[n]=Dactual[n].slice(0,baseD);}
const ch=a=>String.fromCharCode(...a), vals=s=>[...s].map(x=>x.charCodeAt(0));
const good=(a,n,j)=>j>H||j===0||n===j+1||!((a[j]^A[n][j])&7);
const low=([d,n,u])=>{const f=[u];for(let j=0;j<Math.min(d.length,H);j++){f.push(Math.abs(f[j]-d[j]));if(!good(f,n,j+1))return null}return f};
let ptr=[new Set([""])], tr=[null], bs=[];
for(let n=1;n<=N;n++){
 const next=new Set(), edge=new Map();
 for(const k of ptr[n-1]){
  const d=vals(k), e=[];
  for(let u=A[n][0]%8||8;u<=36;u+=8){const f=low([d,n,u]);if(!f)continue;const x=ch(f);next.add(x);e.push([u,x]);}
  if(e.length)edge.set(k,e);
 }
 ptr.push(next);tr.push(edge);
}
let cur=ptr[N];for(let n=N;n>=1;n--){bs[n]=cur;cur=new Set([...tr[n]].filter(([k,e])=>e.some(([u,x])=>cur.has(x))).map(([k])=>k));}
console.log({maxShallow:Math.max(...bs.slice(1).map(x=>x.size))});
let live=new Set([""]), hot=Array(maxDepth+1).fill(null),peak=1;
for(let n=1;n<=N;n++){
 const next=new Set();
 for(const k of live){
  const lowK=k.slice(0,baseD), edges=tr[n].get(lowK)||[];
  for(const [u,x] of edges){
   if(!bs[n].has(x))continue;const f=vals(x);
   for(let j=f.length-1;j<Math.min(k.length,maxDepth);j++)f.push(Math.abs(f[j]-k.charCodeAt(j)));
   for(let j=80;j<f.length&&j<n-1;j++)if(f[j]>1&&!hot[j])hot[j]=[n,f[j]];
   next.add(ch(f));
  }
 }
 live=next;peak=Math.max(peak,live.size);
 
}
const firstClean=hot.findIndex((x,i)=>i>=80&&x===null);
if(firstClean!==90||peak!==790346)throw Error('reset mismatch');
console.log({firstClean,hot:hot.slice(80),peak});

```
