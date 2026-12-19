# Five distinct primality checks are sharp against one missed rejection

December 19, 2026. In the same finite 8,192-half-gap, cap-36 measured off-wall mod-8 color model as the [three-site noiseless result](https://github.com/eliottcassidy2000/math/blob/00a57990d483ad41915e798535bc6f85b86aa1fc/research/fermat-gilbreath-wall-free-three-primality-cuts.md), five primality tests tolerate one missed rejection or erased test. An optimal bank is **{8,14,16,17,19}**. Five are necessary even if the first 65 cuts are allowed and a site may be tested twice. There are exactly 13 minimum banks in the first 30 cuts, all distinct. We do not count the optima through 65. The off-wall binary reset is unchanged, with no primality tests used for that step. No wall colors or additional exact anchors are read. This result does not assume or establish a shorter color cutoff or an unbounded Gilbreath theorem.

In the first 30 cuts, use the 2,343 bad composite-position masks from the noiseless proof. Upper and splice masks coincide, with 414 inclusion-minimal masks. One missed rejection is possible exactly when a bad mask meets the test multiset fewer than twice. Starting at the cost-six upper bound from doubling a valid three-site bank, branch on an under-covered mask: at least one of its currently available test copies must be added. Count the optima once with repetitions and once without them.

For the lower bound through cut 65, start from [Hardy's 55 splice witnesses ruling out every pair](https://github.com/eliottcassidy2000/math/blob/7bfc41b13f409dca0dd3beaa6e8e587dee828aab/research/hardy-gilbreath-three-primality-sites-sharp-through-65.md). Any bank of at most four with a repeated site either already uses at most two sites or can be reduced to two by erasing a singleton. Four distinct sites work only if every triple survives as a clean certificate. Scan four-sets, keeping splice witnesses which pass three or four of the exact pointwise prime tests. When existing witnesses do not exclude a four-set, search for one more that passes a triple. Track the reconstructed endpoint only until the last named cut. This adds 90 witnesses and excludes all four-sets. Every witness agrees with the true integer diagonal at the splice, so following it with the actual suffix preserves all later supplied colors.

The two standalone replays are separate. First, check the exact 30-cut count and upper bound. Second, check the wider lower bound using the search adapted from Hardy.

```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=64, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);
function shapes(end,splice,m){
 const symbol=String.fromCharCode(40);
 const key=(f,b)=>String.fromCharCode(...f)+(b?symbol:"");
 const live=[new Map([[key([],false),{d:[],b:false}]])], edge=[null];
 let a=[];
 for(let n=1;n<=end;n++){
  a=step(a,actual[n-1]);const dest=new Map(), to=new Map();
  for(const [k,{d,b}] of live[n-1]) {
   const g=[];
   for(let u=a[0]%8||8;u<=36;u+=8){
    const f=step(d,u);
    if(f.some((x,j)=>j>0&&n!==j+1&&(x-a[j])%8))continue;
    const c=b||(n<=D+1&&f.at(-1)>1),l=key(f,c);
    if(!dest.has(l))dest.set(l,{d:f,b:c});g.push([u,l]);
   }
   if(g.length)to.set(k,g);
  }
  edge.push(to);live.push(dest);
 }
 let good=new Set([...live[end]].filter(([k,{d,b}])=>b&&(!splice||d.every((u,j)=>u===a[j]))).map(([k])=>k));
 const support=[];support[end]=good;
 for(let n=end;n>0;n--){
  const prev=new Set();
  for(const [k,links] of edge[n]) if(links.some(([,l])=>good.has(l))) prev.add(k);
  good=prev;support[n-1]=good;
 }
 return {good:support[m],edge,support};
}
function masks(end,splice,m){
 const {good,edge,support}=shapes(end,splice,m), paths=new Map();
 const isPrime=(p)=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2};
 function walk(n,k,p,v,w){
  if(n===m){if(good.has(k)&&!paths.has(v))paths.set(v,w);return;}
  for(const [u,l] of edge[n+1].get(k)||[]){
    if(!support[n+1].has(l))continue;
    const z=p+2*u;
    walk(n+1,l,z,v|(isPrime(z)?0:1<<n),w.concat(u));
  }
 }
 walk(0,"",3,0,[]);return [...paths.keys()].sort((a,b)=>a-b);
}

function mathMask(m, ms, f, distinct){
 const bits=w=>{const out=[];while(w){const l=w&-w;out.push(l);w^=l;}return out;};
 const pc=w=>{let c=0;while(w){c++;w&=w-1;}return c;};
 ms=ms.sort((a,b)=>pc(a)-pc(b));ms=ms.filter((w,i)=>!ms.slice(0,i).some(t=>(w&t)===t));
 if(distinct&&ms.some(w=>pc(w)<f))return {infeasible:true,forced:ms.filter(w=>pc(w)<f)};
 let best=6, wins=new Set(), states=new Set();
 function visit(s,t,n){
  if(n>best)return;
  const tag=s+":"+t;if(states.has(tag))return;states.add(tag);
  let arg=null;
  for(const w of ms){
   const d=f-pc(w&s)-pc(w&t);if(d<=0)continue;
   const add=w&~(distinct?s:t);
   if(pc(add)+(distinct?0:pc(add&~s))<d)return;
   if(arg===null||pc(add)<pc(arg[0])||(pc(add)===pc(arg[0])&&d>arg[1]))arg=[add,d];
  }
  if(!arg){if(n<best)wins.clear(),best=n;wins.add(tag);return;}
  if(n+arg[1]>best)return;
  for(const b of bits(arg[0]))if(s&b)visit(s,t|b,n+1);else visit(s|b,t,n+1);
 }
 visit(0,0,0);
 const decode=s=>Array.from({length:m},(_,i)=>i+1).filter(j=>s&(1<<(j-1)));
 return {best,n:wins.size,first:[...wins].slice(0,9).map(w=>w.split(":").map(x=>decode(+x))),constraints:ms.length,states:states.size};
}
const u=masks(65,false,30), l=masks(66,true,30);
if(u.join()!==l.join()||u.length!==2343)throw Error("mask mismatch");
const distinct=mathMask(30,u,2,true), withRepeats=mathMask(30,u,2,false);
if([distinct,withRepeats].some(x=>x.best!==5||x.n!==13))throw Error("count mismatch");
if(u.some(w=>[8,14,16,17,19].filter(j=>w&(1<<(j-1))).length<2))throw Error("bad bank");
console.log({distinct,withRepeats});
```

```js
console.log((()=>{
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=64, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);
function shapes(end,splice,m){
 const symbol=String.fromCharCode(40);
 const key=(f,b)=>String.fromCharCode(...f)+(b?symbol:"");
 const live=[new Map([[key([],false),{d:[],b:false}]])], edge=[null];
 let a=[];
 for(let n=1;n<=end;n++){
  a=step(a,actual[n-1]);const dest=new Map(), to=new Map();
  for(const [k,{d,b}] of live[n-1]) {
   const g=[];
   for(let u=a[0]%8||8;u<=36;u+=8){
    const f=step(d,u);
    if(f.some((x,j)=>j>0&&n!==j+1&&(x-a[j])%8))continue;
    const c=b||(n<=D+1&&f.at(-1)>1),l=key(f,c);
    if(!dest.has(l))dest.set(l,{d:f,b:c});g.push([u,l]);
   }
   if(g.length)to.set(k,g);
  }
  edge.push(to);live.push(dest);
 }
 let good=new Set([...live[end]].filter(([k,{d,b}])=>b&&(!splice||d.every((u,j)=>u===a[j]))).map(([k])=>k));
 const support=[];support[end]=good;
 for(let n=end;n>0;n--){
  const prev=new Set();
  for(const [k,links] of edge[n]) if(links.some(([,l])=>good.has(l))) prev.add(k);
  good=prev;support[n-1]=good;
 }
 return {good:support[m],edge,support};
}

const S=shapes(66,true,65),T=shapes(65,false,65);const isPrime=Array.from({length:4800},(_,x)=>x>=2&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(p=>x%p));
function witness(sh,m,i,j,k0=0){
 const fail=new Set;
 function rec(n,k,p,tail){
  if(n===m)return sh.support[n].has(k)?tail:null;
  const z=n+"|"+k+"|"+(n<j?p:0);if(fail.has(z))return null;
  for(const [u,l] of sh.edge[n+1].get(k)||[]){
   if(!sh.support[n+1].has(l))continue;
   const h=p+2*u;
   if((n+1===i||n+1===j||n+1===k0)&&!isPrime[h])continue;
   const res=rec(n+1,l,h,tail.concat(u));if(res)return res;
  }
  fail.add(z);return null;
 }
 return rec(0,"",3,[]);
}
const m=65;
const W=[], candidates=[],lowerOnly=[],seen=new Set;
function check(t){
 let h=3,good=[];
 for(let j=0;j<m;j++){h+=2*t[j];if(isPrime[h])good.push(j+1);}
 for(const i of good)for(const j of good)if(i<j)seen.add(100*i+j);
}
for(let j=1;j<=m;j++)for(let i=1;i<j;i++)if(!seen.has(100*i+j)){
 const tr=witness(S,66,i,j);
 if(tr){check(tr);W.push(tr);}
 else {
  const ur=witness(T,65,i,j);
  if(ur)lowerOnly.push([i,j]);else candidates.push([i,j]);
 }
}
if(seen.size!==2080||W.length!==55||candidates.length||lowerOnly.length)throw Error("incomplete cover");
function badMask(t){let p=3,b=0n;for(let i=0;i<65;i++){p+=2*t[i];if(!isPrime[p])b|=1n<<BigInt(i);}return b;}
const masks65=W.map(badMask), known=new Set(), open=[];
let initial=0, attempted=0;
for(let a=1;a<=62;a++)for(let b=a+1;b<=63;b++)for(let c=b+1;c<=64;c++)for(let d=c+1;d<=65;d++){
 const pos=[a,b,c,d],s=pos.reduce((t,i)=>t|1n<<BigInt(i-1),0n);
 const fail=t=>{const x=t&s;return !(x&(x-1n));};
 if(masks65.some(fail))continue;
 initial++;
 let resolved=false;
 for(const i of [0,1,2,3]){
  const [p,q,r]=pos.filter((_,j)=>j!==i), id=p+":"+q+":"+r;
  if(known.has(id))continue;
  attempted++;
  const w=witness(S,66,p,r,q);
  if(w){const t=badMask(w);if(!fail(t))throw Error("wrong witness");masks65.push(t);W.push(w);resolved=true;break;}
  if(!witness(T,65,p,r,q)){known.add(id);continue;}
 }
 if(!resolved)open.push(pos);
}
if(initial!==90||attempted!==90||open.length||known.size||W.length!==145)throw Error("wrong lower-bound count");
return {initial,attempted,nw:W.length};
})());
```
