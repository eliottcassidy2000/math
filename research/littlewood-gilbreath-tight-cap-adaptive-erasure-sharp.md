# Adaptive tight-cap reads attain the optimal erasure budget at every earliest deadline

Keep the exact pivot 1985 trusted, use distinct cuts only, and allow **flagged erasures but no wrong bits**. At each eligible cut use its individually tight upper cap; exclude any cap that would reject the measured tape. The [tight-cap bank criterion](https://github.com/eliottcassidy2000/math/blob/5f16fdb97ce5aaa7f01a5f7316485d3f41308e0a/research/weil-gilbreath-tight-cap-pairwise-sufficiency.md) says a common bad tape passes a bank iff the bank has no conflict edge.

With e erasures, **e+2 physical reads** suffice even at the earliest feasible deadline, for every e=0,…,16. Sixteen is the largest possible number of erasures in this menu even with more reads. In particular:

| Flagged erasures | Earliest deadline | Adaptive reads | Fixed reads at that deadline |
|---:|---:|---:|---:|
| 0 | 1997 | 2 | 2 |
| 1 | 2001 | 3 | 3 |
| 2 | 2002 | 4 | 5 |
| 3 | 2003 | 5 | 7 |

Those deadlines are the existing [fixed-prefix feasibility deadlines](https://github.com/eliottcassidy2000/math/blob/7bbc240c5e243d2a0e3cc371626dfe03de0a084e/research/cauchy-gilbreath-tight-cap-earliest-fault-deadlines.md), evaluated at distance e+1. Adaptivity matches them with fewer reads, rather than improving the first possible deadline.

## Optimal-read policy

After r erasures and no received pass, choose the earliest available cut having at least e−r+1 later conflict neighbors before the deadline. If the read passes, query only those neighbors until the first unerased pass. The two passes form an incompatible pair. A non-erased failure rejects the measured tape immediately.

This criterion is exact for the e+2 budget. Before the first pass after r erasures, every candidate first-pass cut must leave at least e−r+1 later neighbors. Otherwise an adversary erases all queried neighbors; with only e−r+1 future queries, it can arrange that there is at most one later surviving pass, and it is a nonneighbor. One way to see necessity is to follow the erasure continuation until the first nonneighbor is queried, answer pass there, and erase all remaining queries; the resulting two-pass set is compatible. If there is no such query, all the at most e−r available distinct neighbors can be erased. The earliest eligible choice leaves the largest remaining suffix for the continuation in which it too is erased, so the greedy scan suffices. Fewer than e+2 reads never work: erase the first e and a single cap cannot exclude bad tapes. To rule out *any* strategy at an earlier deadline, erase a vertex cover of that full prefix of size at most e. Its unerased complement has one common bad tape.

For example with e=3, before any passing report use the possible first-pass cuts **1995, 1998, 1999, 2000** in that order. Their respective fallback lists are **{1997,1998,1999,2000}, {2001,2002,2003}, {2001,2002}, {2001}**. If an earlier listed cut passes, do not proceed along the no-pass list; use only its fallback list. This is a finite adaptive readout result, not a prime-gap statement, and it does not protect the pivot itself.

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


const p=earlyBits(44).P;
const M=1985,L=1986,R=N;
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



const initial={};
for(let n=L;n<=R;n++){const [ks,vs]=save[n];initial[n]=new Map();for(let i=0;i<ks.length;i++)if(B[n].has(ks[i])&&vs[i]===min[n])initial[n].set(ks[i],vs[i]);}

const bit=Array.from({length:N-L+1},(_,i)=>1n<<BigInt(i)), from=[], into=[], multi=[];
let U=new Map();
for(let n=L;n<=N;n++){
 const m=initial[n];if(m.size>1)multi.push(n);
 for(const a of m.keys())U.set(a,(U.get(a)??0n)|bit[n-L]);
 from[n]=[...m.keys()].map(a=>U.get(a));
 if(n===N)break;
 const V=new Map(), [keys,cost]=save[n], [keys2,cost2]=save[n+1], vv=new Map();
 for(let i=0;i<keys2.length;i++)if(B[n+1]?.has(keys2[i])??false)vv.set(keys2[i],cost2[i]);
 for(let i=0;i<keys.length;i++){const a=keys[i],g=U.get(a);if(!g)continue;arcs(a,n+1,(b,u)=>{if(cost[i]+u===vv.get(b))V.set(b,(V.get(b)??0n)|g);});}
 U=V;
}
U=new Map();
for(let n=N;n>=L;n--){
 const m=initial[n];
 for(const a of m.keys())U.set(a,(U.get(a)??0n)|bit[n-L]);
 if(m.size>1)into[n]=[...m.keys()].map(a=>U.get(a));
 if(n===L)break;
 const V=new Map(), [keys,cost]=save[n], [keys2,cost2]=save[n-1], vv=new Map();
 for(let i=0;i<keys.length;i++)if(B[n].has(keys[i]))vv.set(keys[i],cost[i]);
 for(let i=0;i<keys2.length;i++){const a=keys2[i];if(!B[n-1].has(a))continue;let acc=0n;
  arcs(a,n,(b,u)=>{if(cost2[i]+u===vv.get(b))acc|=U.get(b)??0n;});if(acc)V.set(a,acc);
 }U=V;
}

const adj=from.map(G=>G.reduce((x,y)=>x|y,0n));
const conflict=(x,y)=>!(adj[y]&bit[x-L]);
const menu=Array.from({length:N-L+1},(_,j)=>j+L).filter(n=>min[n]>=pref[n]);
function minRead(e,n){
 const M=menu.filter(x=>x<=n),a=[];
 let j=0;
 for(let r=0;r<=e;r++){
  let x=null,Y;
  for(;j<M.length;j++){
   x=M[j];Y=M.slice(j+1).filter(y=>conflict(x,y));
   if(Y.length>=e-r+1){j++;break;}
   x=null;
  }
  if(x===null)return null;
  a.push([x,Y.slice(0,e-r+1)]);
 }
 return a;
}
const Z=[];
for(let e=0;e<=17;e++){
 let l=0,r=menu.length;
 while(l<r){const p=(l+r)>>1;if(minRead(e,menu[p]))r=p;else l=p+1;}
 Z.push({e,n:menu[l]??null,choices:l<menu.length?minRead(e,menu[l]):[]});
}
console.log(Z.map(({e,n,choices})=>({e,n,choices:e<=4?choices:null})));

if(Z.map(x=>x.n).join()!=="1997,2001,2002,2003,2058,2126,2127,2345,2763,3163,3340,3416,3446,3658,3813,4830,4831,")throw Error("wrong deadlines");
```
