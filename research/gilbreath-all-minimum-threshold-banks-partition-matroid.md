# Classification of every globally minimum five-row threshold bank

[Euler's rigid-block proof](https://github.com/eliottcassidy2000/math/blob/4659a51c152de70239f63ba0ca2a35b8ab6d0d16/research/euler-gilbreath-threshold-ceiling-bank-rigid-block.md) shows that every optimal 1,154-read bank on the five-row Gilbreath panel is the compulsory block B={3,…,1114} plus 42 addresses. The exact classification is:

1. Choose all 42 extras from the following **1,666** addresses, with inclusive endpoints:
   [1115,1984], [1986,2055], [2057,2123], [2126,2342], [2344,2761], [2763,2786].
2. At most **16** of the chosen addresses may be **1791 or later**.

The 676 earlier and 990 later eligible addresses therefore give exactly
`Σ_{k=0}^{16} binom(990,k) binom(676,42−k)` optimal banks (about 0.385% of the 42-subsets of eligible addresses). Equivalently these are the bases of the rank-42 truncation of the partition matroid with late capacity 16. The condition does not distinguish any addresses within either band. If all 42 are eligible but k lie in the late band, the *exact* distance is `min(1112,1128−k)`.

## Transport facts

For each bad complete tape x write J(x) for the longest agreement with the true prefix, capped at 44. Through cut 44 all measured half-gaps are least positive residue representatives, so agreeing at j forces J(x)≥j.

- Conditioned on J≥44, the eligible list is exactly the set of late addresses at which every bad complete tape disagrees. The cut-91 min-cost data with first 29 fixed are identical to those with first 44 fixed. Thus J≥29 forces disagreement at every eligible address.
- The cut-91 min-cost data with first three fixed are identical to those with first 28 fixed. Among the 676 initial eligible addresses, a bad tape with J≥3 can agree only at holes 1253,1671,1677,1683. No two holes can agree on one such tape, and no hole can agree with even one of the 990 eligible tail addresses. In contrast, a single complete bad tape with J=28 agrees on **all** 990 eligible tail addresses.
- No bad complete tape agreeing at cut 204 can agree at any eligible address, even without prescribing its prefix.

Each statement is a min-plus transfer on the same shallow states as the [panel ceiling proof](https://github.com/eliottcassidy2000/math/blob/560fd20b2cbc148504224d8aed13b68c3a2d0ff2/research/gilbreath-five-row-threshold-absolute-ceiling.md). A mandatory upper-threshold agreement is imposed by dropping transitions over the endpoint limit. For individual-address tests, a backward reachability pass retains only states supporting a whole suffix. The all-tail witness instead survives the scan through the final append with every requested agreement imposed. It cannot have J≥29, by the first fact.

## Why this classifies all optimal banks

Necessity of eligibility is Euler's cut-44 witness argument: there is a bad complete tape disagreeing at precisely 1,070 positions of B that also agrees at a given ineligible extra address.

For eligible extras, if J≤2, the only possible agreement inside B is 204. When that happens every extra disagrees, more than enough. If J≥29 every extra disagrees. In the middle range 3≤J≤28, the tape agrees exactly J−2 times on B: all the singly successful cuts fail, and cut 204 fails under the first-three condition. Its extra agreements are at most max(k,1), because it must choose between the tail and at most one initial hole. This gives at least `min(1112,1128−k)` disagreements in total (if k=0 the bound from the middle range is 1127). Conversely the stable all-suffix tape caps distance at 1112 for every bank, and the J=28 tail witness gives exactly 1128−k. All assertions refer only to the finite, measured five-row upper-threshold model, with baseline colors exact.

Archive lenses: [a marked pole on the same Smith pencil](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) distinguishes coincident one-view counts from exact named profiles; [the Chan–Pak fixed-short ledger](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) distinguishes one aggregate interval from a genuinely common fiber; [the modular tournament trace readout](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) puts distances on actual observations rather than source-state labels. Here the complete matching structure reduces to a tail capacity, not independent per-cut votes.

## Standalone Node replay

~~~js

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
function early(j,back=null){
 let P=new Map([[ch(trueD[j])+(trueD.slice(1,j+1).some(d=>d.at(-1)>1)?"!":""),pref[j]]]),peak=1;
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
   const cost=c+u;if(!Q.has(r)||Q.get(r)>cost)Q.set(r,cost);
  }
  P=Q;peak=Math.max(peak,Q.size);
 }
 return {P,peak};
}





function marks(seed,gates=new Set()) {
 let P=new Map(seed), snap=[];
 function cache(n){snap[n]=[Float64Array.from(P.keys()),Int32Array.from(P.values())];}
 cache(cut);
 for(let n=cut+1;n<=N;n++){const Q=new Map();for(const [a,c] of P)arcs(a,n,(b,u)=>{const v=c+u;if((!gates.has(n)||v<=pref[n])&&v<(Q.get(b)??Infinity))Q.set(b,v);});P=Q;cache(n);}
 const m=[];let back=new Set(P.keys());
 for(let n=N;n>=cut;n--){const [A,V]=snap[n];let best=Infinity;for(let i=0;i<A.length;i++)if(back.has(A[i]))best=Math.min(best,V[i]);m[n]=2*(best-pref[n]);if(n===cut)break;const Q=new Set();for(const a of snap[n-1][0])arcs(a,n,b=>{if(back.has(b))Q.add(a);});back=Q;}
 return m;
}
function intervals(I){const o=[];for(const x of I){const p=o.at(-1);if(p&&x===p[1]+1)p[1]=x;else o.push([x,x]);}return o;}

function need(x,label){if(!x)throw Error(label);}
const same=(A,B)=>A.size===B.size&&[...A].every(([a,v])=>v===B.get(a));
const Z=early(0).P,A=early(3).P,B=early(28).P,C=early(29).P,E=early(44).P;
need(same(A,B)&&same(C,E),"startup profiles");
const a=marks(E),b=marks(A), eligible=[], initial=[],tail=[],H=[1253,1671,1677,1683];
for(let n=1115;n<=N;n++)if(a[n]>0){eligible.push(n);(n<1791?initial:tail).push(n);}
need(JSON.stringify(intervals(eligible))==="[[1115,1984],[1986,2055],[2057,2123],[2126,2342],[2344,2761],[2763,2786]]","eligible intervals");
need(initial.filter(n=>b[n]<=0).join()==H.join()&&initial.length===676&&tail.length===990,"two bands");
function forced(seed,gates) {
 const F=new Set(gates); let P=new Map(seed);
 for(let n=cut+1;n<=N;n++){
  const R=new Map();
  for(const [a,c] of P)arcs(a,n,(b,u)=>{const v=c+u;if((!F.has(n)||v<=pref[n])&&v<(R.get(b)??Infinity))R.set(b,v);});
  if(!R.size)return 0;P=R;
 }
 return P.size;
}
need(forced(B,tail)===34,"single entire tail witness");
const U=marks(Z,new Set([204]));need(eligible.every(n=>U[n]>0),"204 interaction");
for(let i=0;i<H.length;i++){
 const V=marks(B,new Set([H[i]]));
 need(tail.every(n=>V[n]>0),"hole and tail interaction");
 need(H.slice(i+1).every(n=>V[n]>0),"two hole interaction");
}
const choose=(n,k)=>{let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
let count=0n;for(let k=0;k<=16;k++)count+=choose(990,k)*choose(676,42-k);
need(count.toString()==="3324486876531771553560999742177617663808956180143456322953355209556202920139773600","bank count");
console.log(JSON.stringify({eligible:intervals(eligible),initial:initial.length,tail:tail.length,count:count.toString()}));
~~~
