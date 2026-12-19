# Gilbreath carry tolerances: first incompatible pair and a common sharp late trace

In the finite 8192-half-gap, cap-36, five-row model of [the exact carry pivot](https://github.com/eliottcassidy2000/math/blob/74a8ec77288be633dcfe2f570503c8278637f462/research/gilbreath-unique-endpoint-pivot-and-arbitrary-suffix-banks.md), fix the exact (zero-excess) carry at cut 1985 and a true prefix of length 29–44. All excesses are in full prime-endpoint units, twice the sums of half-gap differences.

## Early: sharp individually, not jointly

At cuts 1995 and 1997 the individual minimum excesses are 320 and 368. **No complete bad tape attains both.** Simultaneous upper tolerances work iff the pair dominates `(320,384)` or `(336,368)` componentwise. Both frontier pairs are attained. The replay enumerates every exact cumulative cost at 1995, runs the same state to 1997, and requires a full suffix.

This also gives the first failure in chronological order for installing each post-pivot cut's individual minimum as a cap: the joint bank through 1996 still works; at 1997 it does not.

## Late: sharp and joint

One full tape with exact carry at 1985 attains the pointwise minimum throughout the entire suffix from 5803: excess **+16** through 5871, then **0** starting at 5872. Its shallow state already matches truth at 5804 while the endpoint is still +16. From 5805 through 5871 it copies the true gaps, then uses 3 instead of the actual half-gap 11 at 5872. At 5873 the true half-gap 7 reunites both endpoint and shallow state, allowing the actual suffix.

Consequently, for a bank at cuts at least 5803 with reported intervals containing the true endpoint, a bad tape with the exact middle carry passes iff **every selected window interval has upper tolerance at least 16**. The least number of rejecting reports equals the number of selected window intervals with tolerance below 16: each by itself excludes the exact carry and the common witness attains the bound. If the cheaper carry is allowed, the earlier common exact suffix still passes every such bank.

## Why the replay is exact

The linked pivot classification establishes a unique shallow state at the exact carry for both prefix lengths 29 and 44, hence for all intervening prefix lengths by nesting. A forward scan keeps the minimum cumulative cost per exact shallow state (a smaller cost is never worse for subsequent upper caps using the same transitions). A reverse scan from the last cut marks precisely those states that extend to a full tape. At 1995 the replay retains every exact cost, to distinguish two observer budgets. At 5873 a common path reaches the true state with true cumulative cost and copies the rest. No inference about infinite prime inputs is made.

The [archive's carrier/observer distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) is literal here: many late endpoints see one common carry trajectory, whereas two individually possible early reports need not have a common history.

## Node replay

The panel and prefix initialization are adapted from the linked pivot classification. The exact two-cost scan and joint floor replay are separate.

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





const minref=[0], need=[0n];for(let n=1;n<=N;n++){minref[n]=minref[n-1]+((actual[n-1]&7)||8);need[n]=BigInt((pref[n]-minref[n])/8);}
const bits=need.map(n=>1n<<n), mask=(bits[N]<<1n)-1n;


const p=earlyBits(44).P;
const M=1985,L=1986,R=5873;
let P=p;
for(let n=cut+1;n<=M;n++){
 const Q=new Map(),u0=(actual[n-1]&7)||8;
 for(const [a,v] of P)arcs(a,n,(b,u)=>{const z=(v<<BigInt((u-u0)/8))&(n===M?bits[n]:mask);if(z)Q.set(b,(Q.get(b)??0n)|z);});P=Q;
}
if(P.size!==1) throw Error('wrong starting state');
const id=[...P.keys()][0], C=(X,t,lim=Infinity)=>{
 const B=new Map();
 for(const [a,v] of X)arcs(a,t,(b,u)=>{const w=v+u;if(w<=lim&&w<(B.get(b)??Infinity))B.set(b,w);});return B;
};
let F=new Map([[id,pref[M]]]), save=[];
for(let n=M+1;n<=N;n++){F=C(F,n);if(n>=L)save[n]=[Float64Array.from(F.keys()),Int32Array.from(F.values())];}
let viable=new Set(F.keys()), B=[], min=[];
for(let n=N;n>=L;n--){
 const [ks,vs]=save[n]; let q=Infinity;for(let i=0;i<ks.length;i++)if(viable.has(ks[i]))q=Math.min(q,vs[i]);
 if(n<=R){B[n]=viable;min[n]=q;}
 if(n>L){const V=new Set();for(const a of save[n-1][0])arcs(a,n,b=>{if(viable.has(b))V.add(a);});viable=V;}
}

const i=1995,j=1997;
let Z=new Map([[id,1n]]), base=0;
for(let n=M+1;n<=i;n++){
 let W=new Map(), u0=(actual[n-1]&7)||8;base+=u0;
 for(const [a,b] of Z)arcs(a,n,(z,u)=>W.set(z,(W.get(z)??0n)|(b<<BigInt((u-u0)/8))));
 Z=W;
}
const allPairs=[];
for(let k=0;k<=4*(i-M);k++){
 let K=new Map(),t=pref[M]+base+8*k;
 for(const [a,b] of Z)if((b>>BigInt(k))&1n)K.set(a,t);
 for(let n=i+1;n<=j;n++)K=C(K,n);
 let v=Infinity; for(const [a,b] of K)if(B[j].has(a))v=Math.min(v,b);
 if(Number.isFinite(v))allPairs.push([2*(t-pref[i]),2*(v-pref[j])]);
}
const pareto=allPairs.filter(([a,b],k)=>!allPairs.slice(0,k).some(([c,d])=>d<=b));
let states=new Map([[id,pref[M]]]), counts=[];
for(let n=M+1;n<=j;n++){states=C(states,n,min[n]);for(const a of states.keys())if(!B[n].has(a))states.delete(a);counts.push(states.size);}
const tolls=Array.from({length:12},(_,k)=>2*(min[M+1+k]-pref[M+1+k]));

if(JSON.stringify(pareto)!=="[[320,384],[336,368]]"||
   counts.length!==12||counts.at(-1)!==0||!counts.slice(0,-1).every(x=>x>0))throw Error("wrong early budget");
let J=new Map(),L0=5803,R0=5873, seen=[];
const [kk,vv]=save[L0];
for(let i=0;i<kk.length;i++)if(B[L0].has(kk[i])&&vv[i]===min[L0])J.set(kk[i],vv[i]);
for(let n=L0;n<=R0;n++){
 if(n>L0){J=C(J,n,min[n]);for(const a of J.keys())if(!B[n].has(a))J.delete(a);}
 const cost=min[n]-pref[n], state=[...J.keys()][0];
 if(J.size!==1||cost!==(n<5872?8:0))throw Error("wrong common window");
 if((n===5804||n===5873)&&state!==pack(colors[n]))throw Error("wrong exact splice");
 if([5803,5804,5871,5872,5873].includes(n))seen.push([n,actual[n-1],cost,lim.map(v=>Math.floor(state/v)%64)]);
}
console.log(JSON.stringify({pareto,counts,tolls,seen}));
~~~
