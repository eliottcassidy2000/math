# One early Gilbreath tolerance trade costs 320 permanently in the late endpoint profile

Start with the [exact carry at cut 1985](https://github.com/eliottcassidy2000/math/blob/74a8ec77288be633dcfe2f570503c8278637f462/research/gilbreath-unique-endpoint-pivot-and-arbitrary-suffix-banks.md). At cuts 1995 and 1997 there are two minimal admissible upper-tolerance pairs, [(320,384) and (336,368)](https://github.com/eliottcassidy2000/math/blob/83a3c03fbdb71a72ad52983075045ed513c4d8eb/research/weil-gilbreath-carry-tolerance-first-incompatible-pair.md). Units here are full endpoint units, twice the half-gap sum.

The two branches have different exact shallow-state cost maps just after 1997. At cut **2056**, for the first time, their domains match and the per-state minimal cost of the first branch is **320 higher for every state**. From then on any common later color or suffix constraint sees exactly that same cost translation. It is a difference of minimal costs, not equality of the sets of all exact carries.

This has a sharp consequence. With `(336,368)`, an exact bad tape passes the true endpoint at cut 5872 and every later cut. With `(320,384)`, **no true upper threshold at any cut 5803–8192 passes a bad tape**. Full-suffix-supported endpoint minima for the first branch stay +336 through 5871, drop to +320 at 5872, and bottom out at **+48** over the entire remaining panel. This also shows why the earlier `(320,384)` route cannot appear in the [43-edit earliest-return witnesses](https://github.com/eliottcassidy2000/math/blob/cffd9831ab8b628ba8818f039109f3f7f6bb9fcc/research/littlewood-gilbreath-pivot-43-edit-exchange.md).

## Proof structure

Keep, for each six-slot shallow diagonal, the minimum cost among histories passing the two caps. Future transitions depend only on that diagonal and n and add the same gap increment in either branch. So once the two full maps coincide up to an additive constant, induction preserves the identity. The replay tests every cut starting at 1997 and identifies the first equality at 2056. A backward pass filters states that have a full remaining color suffix. Applying the same filter to the translated maps preserves the translation. The replay also gives the translated profiles under the stronger requirement that the suffix use the true half-gaps, not merely any legal continuation.

The pivot and all observations are the finite cap-36 five-row model. This is not a claim about any asymptotic prime gap.

```js

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=100, actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};


const H=5,cut=91,lim=Array.from({length:H+1},(_,i)=>64**i),colors=[[]],pref=[0];
for(let i=1;i<=N;i++){colors.push(step(colors[i-1],actual[i-1]).slice(0,H+1));pref.push(pref.at(-1)+actual[i-1]);}
const trueD=[[]];for(let i=1;i<=cut;i++)trueD.push(step(trueD[i-1],actual[i-1]));
const ch=a=>String.fromCharCode(...a), pack=a=>a.slice(0,H+1).reduce((s,x,j)=>s+x*lim[j],0);
function arcs(a,n,out){
 const c=colors[n];
 src:for(let u=(c[0]&7)||8;u<=36;u+=8){
  let k=u,v=u;
  for(let j=1;j<=H;j++){
   v=Math.abs(v-Math.floor(a/lim[j-1])%64);
   if((v^c[j])&7)continue src;
   k+=v*lim[j];
  }
  out(k,u);
 }
}
function earlyBits(j,back=null){
 let P=new Map([[ch(trueD[j])+(trueD.slice(1,j+1).some(d=>d.at(-1)>1)?"!":""),1n]]),peak=1;
 for(let n=j+1;n<=cut;n++){
  const Q=new Map(),a=colors[n];
  for(const [k,c] of P)src:for(let u=(a[0]&7)||8;u<=36;u+=8){
   const f=[u];for(let h=1;h<n;h++){
    const v=Math.abs(f[h-1]-k.charCodeAt(h-1));f.push(v);
    if(h<=H&&h<n-1&&((v^a[h])&7))continue src;
   }
   const b=k.length>n-1||f.at(-1)>1;
   if(n===cut&&!b)continue;
   const r=n===cut?pack(f):ch(f)+(b?"!":"");
   if(n===cut&&back&&!back.has(r))continue;
   const base=(a[0]&7)||8; const cost=c<<BigInt((u-base)/8);Q.set(r,(Q.get(r)??0n)|cost);
  }
  P=Q;peak=Math.max(peak,Q.size);
 }
 return {P,peak};
}





const minref=[0], need=[0n];for(let n=1;n<=N;n++){minref[n]=minref[n-1]+((actual[n-1]&7)||8);need[n]=BigInt((pref[n]-minref[n])/8);}
const bits=need.map(n=>1n<<n), mask=(bits[N]<<1n)-1n;




function s(P,n,lim){
 let Q=new Map();for(const [k,c] of P)arcs(k,n,(j,u)=>{const w=c+u-actual[n-1];if(2*w<=lim&&w<(Q.get(j)??Infinity))Q.set(j,w);});return Q;
}
let p=new Map([[5368984065,0]]),q=new Map(p),join=0,diff=null,history=[];
for(let n=1986;n<=8192;n++){
 p=s(p,n,n===1995?320:n===1997?384:Infinity);
 q=s(q,n,n===1995?336:n===1997?368:Infinity);
 const [a,b]=[Math.min(...p.values()),Math.min(...q.values())];
 if(n>=1995&&n<=2007)history.push([n,p.size,q.size,2*(a-b)]);
 if(n>=1997&&p.size===q.size&&[...p].every(([k,c])=>c-q.get(k)===a-b)){
  join=n;diff=2*(a-b);break;
 }
}
if(join!==2056||diff!==320)throw Error('translation');
console.log({join,diff});

function intervals(a){
 const r=[];for(const [n,c] of a){const q=r.at(-1);if(q&&q[1]+1===n&&q[2]===c)q[1]=n;else r.push([n,n,c]);}return r;
}
function run(p,q){
 const M=1985, F=[];F[M]=new Map([[5368984065,0]]);
 for(let n=M+1;n<=N;n++){
  const Y=new Map(),cap=n===1995?p:n===1997?q:Infinity;
  for(const [a,c] of F[n-1])arcs(a,n,(b,u)=>{const v=c+u-actual[n-1];if(2*v<=cap&&v<(Y.get(b)??Infinity))Y.set(b,v);});
  F[n]=Y;
 }
 let V=new Set(F[N].keys()),T=V,a=[],z=[];
 const low=(S,n)=>Math.min(...[...S].map(k=>F[n].get(k)));
 for(let n=N;n>=1985;n--){
  if(n>=5803){a.push([n,2*low(V,n)]);z.push([n,2*low(T,n)]);}
  if(n===1985)break;const W=new Set(),Y=new Set();
  for(const k of F[n-1].keys())arcs(k,n,(b,u)=>{
   if(V.has(b))W.add(k);if(u===actual[n-1]&&T.has(b))Y.add(k);
  });V=W;T=Y;
 }
 return {p,q,full:intervals(a.reverse()),stable:intervals(z.reverse())};
}

const A=run(320,384),B=run(336,368);
for(const field of ["full","stable"]){
 const x=A[field],y=B[field];
 if(JSON.stringify(x.map(([lo,hi,v])=>[lo,hi,v-320]))!==JSON.stringify(y))throw Error("suffix translation");
 if(Math.min(...x.map(z=>z[2]))!==48||x[0].join()!=="5803,5871,336"||x[1][2]!==320)throw Error("cost profile");
}
console.log({earlyFirst:A.full.slice(0,2),lateFirst:B.full.slice(0,2),end:[A.full.at(-1),B.full.at(-1)]});
```
