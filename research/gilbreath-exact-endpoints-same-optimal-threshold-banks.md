# Keeping the exact endpoint does not improve the optimal five-row Gilbreath banks

Replace each measured upper-threshold bit by its **full integer endpoint** (or just by equality to the true endpoint). Score symbol errors by Hamming distance, with no extra restrictions on the value of a wrong symbol. In the [finite 8192-gap cap-36 five-row model](https://github.com/eliottcassidy2000/math/blob/560fd20b2cbc148504224d8aed13b68c3a2d0ff2/research/gilbreath-five-row-threshold-absolute-ceiling.md), this stronger observation has exactly the same:

1. individually successful addresses;
2. all-address distance at every deadline, including the ceiling 1112;
3. global minimum-size curve at every distance, and **every** minimum bank (including the exceptional 1070-distance class).

In particular the [unequal-price algorithm among minimum-read banks](https://github.com/eliottcassidy2000/math/blob/adb5db39dab6632fb926b55450458636ca81e9e6/research/euler-gilbreath-optimal-threshold-banks-weighted-exchange.md) selects the same candidates for both observers. This does not assert that all nonoptimal banks on all address palettes have the same distance. It concerns only endpoint reads and exact baseline colors, not the infinite conjecture.

## The exact witnesses

An upper-comparison disagreement is always an exact-endpoint disagreement, so all threshold lower bounds remain valid. To show the reverse statements one must keep **actual equality**, not minimum sums or a bound that happens to be negative. The replay gives these complete bad-tape facts:

- Unconditioned, the late successful singleton equality cuts are [92,203]∪[205,1114]. Earlier cuts have the same classification by least positive representatives and the old cut-44 witness matching the actual first 44 gaps.
- One tape matches the first two gaps and **every exact endpoint from 1115 to 8192**. By 1120 a reachable bad history also has the identical true six-slot state, so the actual remaining gaps can be appended without repair. It cannot match the third gap, by the threshold result. This is the exact form of the common late witness.
- With the first 44 gaps fixed, the exact singleton disagreements forced on every complete bad tape are precisely the same 1666 eligible additions as before. With cut 204 constrained to exact equality, the exact forced-disagreement additions are [1115,3161]∪[3163,3338]∪[3340,3383]. There is a complete bad tape matching the first two gaps **and** exact equality at 204.
- With the first 28 gaps fixed, a complete bad tape can match exact equality at all 990 eligible tail cuts together. Each of the four named holes separately also admits exact equality together with that same fixed prefix (the four witnesses need not be identical).

The first-44 witness immediately bounds every deadline by D−44, and the single exact late witness bounds all deadlines by 1112. Thus the lower-bound bank constructions remain sharp. For classification, the [global bank proof](https://github.com/eliottcassidy2000/math/blob/756be9e7bf583c819428b105a81bcf54e0f54727/research/gilbreath-global-threshold-budget-for-every-distance.md) uses only the behaviors listed above for its exclusion witnesses. Specifically, the exact first-two and first-44 witnesses force the same shared block / equal-size arms at distances ≥1071; exact agreement with prefix 44 excludes every ineligible coordinate; and the exact first-28 tail and hole witnesses enforce the same late capacity. At distance 1070 the exact cut-204 conditional census gives exactly the old supplements, with the same option to drop one shared cut and use a justified pair instead. Thus the earlier sufficiency holds for precise endpoints, while the re-established witnesses prove necessity.

## Why the exact computation is valid

Let the running baseline be the sum of least positive half-gap representatives modulo 8. Every cumulative half-gap sum is baseline plus eight times a nonnegative integer. Keep a **bitset of all such integers** at each state; each raw gap shifts a bitset and merging histories takes its union. This is done before the cut-91 bad-state projection as well, not just in the shallow pass. Dropping a carry above the final true carry is safe because increments are nonnegative. The suffix reachability scan includes paths with large total carries: after the last queried exact endpoint, the rest of the tape need not match any endpoint. Whole-suffix equality witnesses instead apply a single-bit mask at each named address.

Archive lenses: the [marked Newton basis](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) keeps integral comparison stages rather than just a minimum; [closed prime-ending currents](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) separate compatibility across all transitions from one favorable local comparison; [ternary Pollock local densities](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9) distinguish local matching from an integer realization. The exact full-suffix witness, rather than any density argument, closes the endpoint question here.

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
function exact(seed,goals=()=>false,stop=N) {
 let P=new Map([...seed].map(([a,v])=>[a,BigInt(v)])), all=[], join=[], ways=[];
 ways[cut]=P.size;
 for(let n=cut+1;n<=stop;n++){
  const Q=new Map(), u0=(actual[n-1]&7)||8;
  for(const [a,v] of P)arcs(a,n,(b,u)=>{
   let t=(v<<BigInt((u-u0)/8))&(goals(n)?bits[n]:mask);
   if(t)Q.set(b,(Q.get(b)??0n)|t);
  });
  P=Q;ways[n]=P.size;
  if((P.get(pack(colors[n]))??0n)&bits[n])join.push(n);
  if(!P.size)return {fail:n,all,join,ways};
 }
 return {fail:0,all,join,ways};
}
function eqSupported(seed,gates=new Set()){
 // Suffix routing must include high-cost states even if the exact-prefix scan truncates those states.
 let rr=new Map([...seed].map(([a,v])=>[a,BigInt(v)])), catchAt=[], reach=[];
 reach[cut]=Float64Array.from(rr.keys());
 for(let n=cut+1;n<=N;n++){
  const Q=new Map(), u0=(actual[n-1]&7)||8;
  for(const [a,v] of rr)arcs(a,n,(b,u)=>Q.set(b,(Q.get(b)??0n)|((v<<BigInt((u-u0)/8))&(gates.has(n)?bits[n]:mask))));
  rr=Q; reach[n]=Float64Array.from(rr.keys());
  catchAt[n]=Float64Array.from([...rr].filter(([a,v])=>v&bits[n]).map(x=>x[0]));
 }
 let back=new Set(rr.keys()),yes=[],sz={};
 for(let n=N;n>cut;n--){
   const k=catchAt[n].filter(a=>back.has(a)).length;if(k){yes.push(n);sz[n]=k;}
   const P=new Set();for(const a of reach[n-1])arcs(a,n,b=>{if(back.has(b))P.add(a);});back=P;
 }
 return {yes:yes.reverse(),sz};
}

const Z=earlyBits(0).P,T=earlyBits(2).P,W=earlyBits(28).P,F=earlyBits(44).P;
const equalSet=(z,g)=>new Set(eqSupported(z,g).yes);
const missing=(s,lo,hi)=>intervals(Array.from({length:hi-lo+1},(_,i)=>i+lo).filter(n=>!s.has(n)));
const plain=missing(equalSet(Z),92,N),bind44=missing(equalSet(F),1115,N);
const bind204=missing(equalSet(Z,new Set([204])),1115,N);
const hole2=equalSet(T,new Set([204])).has(204);
const fail2=exact(T,n=>n>=1115);
const E=new Set(Array.from({length:2786-1790},(_,i)=>1791+i).filter(n=>bind44.some(([a,b])=>a<=n&&n<=b)));
const tailW=exact(W,n=>E.has(n));
const hs=[1253,1671,1677,1683].map(h=>exact(W,n=>n===h).fail);
const o={plain,bind44,bind204,hole2,fail2:fail2.fail,tailW:tailW.fail,hs,splice:fail2.join[0]};
const expect={plain:[[92,203],[205,1114]],bind44:[[1115,1984],[1986,2055],[2057,2123],[2126,2342],[2344,2761],[2763,2786]],
 bind204:[[1115,3161],[3163,3338],[3340,3383]],hole2:true,fail2:0,tailW:0,hs:[0,0,0,0],splice:1120};
if(JSON.stringify(o)!==JSON.stringify(expect))throw Error(JSON.stringify(o));
console.log(JSON.stringify(o));
~~~
