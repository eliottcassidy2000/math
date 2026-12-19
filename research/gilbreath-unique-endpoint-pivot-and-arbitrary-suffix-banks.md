# The sole effective middle-endpoint upgrade, even with arbitrary later banks

In the finite 8192-gap, cap-36, five-row Gilbreath panel, fix a true gap prefix of length j with 0≤j≤44. Take one middle address m>j and an arbitrary set of later addresses, each read either by a true upper threshold or by exact endpoint equality. Switching the middle read from upper threshold to equality changes existence of a complete bad tape **exactly** in the following case:

- **29≤j≤44**;
- **m=1985**;
- the later bank includes at least one cut in **[5803,5871]**, and includes **no** cut below 5803.

In particular no collection of later cuts outside the 69-cut window can jointly reveal the carry if none does individually. The result extends [Euler's single-later-read window](https://github.com/eliottcassidy2000/math/blob/6f498f6503e52d66f93a29c9a9dcb5587749bab6/research/gilbreath-69-cut-window-for-exact-carry-separation.md) and the [three-cut example](https://github.com/eliottcassidy2000/math/blob/0bb2f0091695831cfa0d47d55f438e17812bfc09/research/gilbreath-exact-endpoint-beats-threshold-outside-eligible-palette.md).

## Why there are no additional middle pivots

At cuts ≤91 an upper pass already fixes every prefix source to its least positive residue representative, so it is an equality pass. For later cuts, compute jointly the six-slot state and the set of possible endpoint carries, discarding states that lack a full suffix. If a bad history reaches the true endpoint *and* true shallow state at one cut, appending the actual gaps yields a single bad complete tape that agrees at every later cut.

The replays give these common suffix splices and pre-splice profiles:

| Fixed prefix | A true-state exact splice | Middle cuts before the splice that admit an upper pass |
|---|---:|---|
| 0–2 | 1120 | 204, 1115–1119 |
| 3–28 | 1792 | 1253, 1671, 1677, 1683, 1791 |
| 29–44 | 2793 | 1985, 2056, 2124, 2125, 2343, 2762, 2787–2792 |

For each row, the smallest fixed prefix bounds the possible agreeing states from above, and the largest fixed prefix supplies the splice. At every listed middle cut except 1985 the upper-pass carry is already zero. At 1985 the extremes 29 and 44 both admit the same single shallow state with endpoint excess either −16 or 0; nesting gives the same for all intervening prefixes. Nothing before the splice is lost merely by ignoring later constraints: absence of a full shallow suffix was checked.

## Why arbitrary suffix banks add no hidden synergy

Starting with the larger carry (exact equality at 1985), full-suffix-supported minima are positive at every later cut below 5872. Starting with the smaller carry, they shift by 16 and are positive at every later cut below 5803. These lower bounds rule out *any* observer that accepts equality or an upper pass at an earlier address.

In the other direction, there is a **single complete bad tape per carry** that agrees in exact endpoints at *every* suffix cut starting at the corresponding first possible cut. The cheaper carry agrees from 5803 and joins the actual shallow state at 5804. The exact carry agrees from 5872 and joins it at 5873. Hence **any subset** of the admissible suffix can be selected, even with a mixture of equality and upper reads. The 69-cut window is not masking a higher-order interaction on the same carried state.

Archive lenses: [ramification cluster trees](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) retain how far a fixed mark really lifts; [rooted tournament observations](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) distinguish a shared underlying contact from repeated reports of it; [the cubic Moore closure and the second orientation at 65](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7) distinguish the first admissible lift from a later genuinely different read. Here the exact splice proves common realizability; no assertion about the infinite prime-input conjecture or about arbitrary banks with additional pre-middle observations is made.

## Node replay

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





function marks(seed) {
 let P=new Map(seed), snap=[];
 function cache(n){snap[n]=[Float64Array.from(P.keys()),Int32Array.from(P.values())];}
 cache(cut);
 for(let n=cut+1;n<=N;n++){const Q=new Map();for(const [a,c] of P)arcs(a,n,(b,u)=>{const v=c+u;if(v<(Q.get(b)??Infinity))Q.set(b,v);});P=Q;cache(n);}
 const m=[];let back=new Set(P.keys());
 for(let n=N;n>=cut;n--){const [A,V]=snap[n];let best=Infinity;for(let i=0;i<A.length;i++)if(back.has(A[i]))best=Math.min(best,V[i]);m[n]=2*(best-pref[n]);if(n===cut)break;const Q=new Set();for(const a of snap[n-1][0])arcs(a,n,b=>{if(back.has(b))Q.add(a);});back=Q;}
 return m;
}
function intervals(I){const o=[];for(const x of I){const p=o.at(-1);if(p&&x===p[1]+1)p[1]=x;else o.push([x,x]);}return o;}

const minref=[0], need=[0n];for(let n=1;n<=N;n++){minref[n]=minref[n-1]+((actual[n-1]&7)||8);need[n]=BigInt((pref[n]-minref[n])/8);}
const bits=need.map(n=>1n<<n), mask=(bits[N]<<1n)-1n;

function census(seed){
 let rs=new Set(seed.keys()), forward=[],back=[];forward[cut]=Float64Array.from(rs);
 for(let n=cut+1;n<=N;n++){const Q=new Set();for(const a of rs)arcs(a,n,b=>Q.add(b));rs=Q;forward[n]=Float64Array.from(rs);}
 back[N]=rs;
 for(let n=N;n>cut;n--){const Q=new Set();for(const a of forward[n-1])arcs(a,n,b=>{if(back[n].has(b))Q.add(a);});back[n-1]=Q;}
 let P=new Map(seed), out=[],solo=[],splice=0;
 for(let n=cut+1;n<=N;n++){
  const Q=new Map(),u0=(actual[n-1]&7)||8;
  for(const [a,v] of P)arcs(a,n,(b,u)=>{if(!back[n].has(b))return;const z=(v<<BigInt((u-u0)/8))&mask;if(z)Q.set(b,(Q.get(b)??0n)|z);});P=Q;
  if((P.get(pack(colors[n]))??0n)&bits[n]){splice=n;break;}
  const lo=new Map(),eq=new Map(), bound=(bits[n]<<1n)-1n;let carriers=[];
  for(const [a,v] of P){const x=v&bound;if(x){let k=(x&(-x)).toString(2).length-1;lo.set(a,minref[n]+8*k);carriers.push([a,2*(minref[n]+8*k-pref[n]),!!(v&bits[n])]);}if(v&bits[n])eq.set(a,pref[n]);}
  if(lo.size&&!eq.size)solo.push(n);if(!lo.size||!eq.size)continue;
  const idx=[],marg=[];
  function stepcost(X,t){const R=new Map();for(const [a,v] of X)arcs(a,t,(b,u)=>{if(back[t].has(b)&&v+u<(R.get(b)??Infinity))R.set(b,v+u);});return R;}
  let U=lo,V=eq;
  for(let t=n+1;t<=N;t++){
   U=stepcost(U,t);V=stepcost(V,t);const a=2*(Math.min(...U.values())-pref[t]),b=2*(Math.min(...V.values())-pref[t]);
   if(a<=0&&b>0){idx.push(t);marg.push([a,b]);}
  }
  out.push([n,carriers.length,carriers.map(p=>p.slice(1)),intervals(idx),[...new Set(marg.map(x=>x.join(",")))]]);
 }
 return {splice,out,solo};
}

function allGate(seed){
 const M=1985;let P=new Map(seed);
 for(let n=cut+1;n<=M;n++){
  const Q=new Map(),u0=(actual[n-1]&7)||8;
  for(const [a,v] of P)arcs(a,n,(b,u)=>{const z=(v<<BigInt((u-u0)/8))&(n===M?(bits[n]<<1n)-1n:mask);if(z)Q.set(b,(Q.get(b)??0n)|z);});P=Q;
 }
 if(P.size!==1||[...P.values()][0]!==(bits[M]|(bits[M]>>1n)))throw Error("unexpected carry");
 const id=[...P.keys()][0];let F=new Map([[id,pref[M]]]), snap=[];
 function step(X,t,limit){const R=new Map();for(const [a,v] of X)arcs(a,t,(b,u)=>{if(v+u<=limit&&v+u<(R.get(b)??Infinity))R.set(b,v+u);});return R;}
 for(let n=M;n<=N;n++){snap[n]=F;if(n<N)F=step(F,n+1,Infinity);}
 let back=new Set(F.keys()),d=[], prev;
 for(let n=N;n>M;n--){
  d[n]=Math.min(...[...snap[n]].filter(z=>back.has(z[0])).map(z=>z[1]))-pref[n];
  prev=new Set();for(const a of snap[n-1].keys())arcs(a,n,b=>{if(back.has(b))prev.add(a);});back=prev;
 }
 const cases=[];
 for(const delta of [0,8]){
  let R=new Map([[id,pref[M]-delta]]),fail=0,reads=0;
  for(let n=M+1;n<=N;n++){if(d[n]<=delta)reads++;R=step(R,n,d[n]<=delta?pref[n]:Infinity);if(!R.size){fail=n;break;}}
  cases.push({delta,fail,reads,end:R.size});
 }
 return {cases,windows:intervals(d.flatMap((z,i)=>z>0&&z<=8?[i]:[])), potential:intervals(d.flatMap((z,i)=>z<=0?[i]:[]))};
}

function exactTail(seed,M,delta,start){
 let P=new Map(seed);
 for(let n=cut+1;n<=M;n++){
  let Q=new Map(),u0=(actual[n-1]&7)||8;
  for(let [a,v] of P)arcs(a,n,(b,u)=>{
   let x=(v<<BigInt((u-u0)/8))&(n===M?(bits[n]>>BigInt(delta)):mask);
   if(x)Q.set(b,(Q.get(b)??0n)|x);
  });P=Q;
 }
 let join=0;
 for(let n=M+1;n<=N;n++){
  let Q=new Map(),u0=(actual[n-1]&7)||8;
  for(let [a,v] of P)arcs(a,n,(b,u)=>{
   let x=(v<<BigInt((u-u0)/8))&(n>=start?bits[n]:mask);
   if(x)Q.set(b,(Q.get(b)??0n)|x);
  });P=Q;
  if(!P.size) throw Error("no exact suffix at "+n);
  if(!join&&n>=start&&((P.get(pack(colors[n]))??0n)&bits[n]))join=n;
 }
 return join;
}
const cache=new Map();
for(const j of [0,2,3,28,29,44])cache.set(j,earlyBits(j).P);
const rows=[];
for(const j of [0,3,28,29,44]){
 const x=census(cache.get(j)), low=x.out.flatMap(([n,k,C])=>C.some(z=>z[0]<0)?[n]:[]);
 rows.push([j,x.splice,x.solo,low]);
}
const small2=exactTail(cache.get(2),91,0,1115);
const common=allGate(cache.get(44));
const a=exactTail(cache.get(44),1985,1,5803),b=exactTail(cache.get(44),1985,0,5872);
if(JSON.stringify(rows)!=="[[0,1120,[],[]],[3,1792,[],[]],[28,1792,[],[]],[29,2793,[],[1985]],[44,2793,[],[1985]]]"||
   small2!==1120||JSON.stringify(common.windows)!=="[[5803,5871]]"||
   JSON.stringify(common.potential)!=="[[5872,8192]]"||a!==5804||b!==5873)
 throw Error("incorrect pivot classification");
console.log(JSON.stringify({rows,small2,window:common.windows,upperStart:5803,equalityStart:5872,joinCheap:a,joinExact:b}));
~~~
