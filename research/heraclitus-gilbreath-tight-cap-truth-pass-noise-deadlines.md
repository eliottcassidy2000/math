# Vertex-cover fault distance and exact deadlines at the 1985 tight caps

December 19, 2026. In the fixed five-row Gilbreath panel, condition on the true prefix and the **trusted exact endpoint at 1985**, as in [Weil's tight-cap pairwise sufficiency theorem](https://github.com/eliottcassidy2000/math/blob/5f16fdb97ce5aaa7f01a5f7316485d3f41308e0a/research/weil-gilbreath-tight-cap-pairwise-sufficiency.md). At each later cut use its individually least feasible bad endpoint as the upper cap.

**Important restriction:** a test must accept the genuine tape. The replay shows that these usable tight caps are exactly **1986–5993**, 4,008 addresses. At each later cut the individually least bad endpoint is already below the genuine endpoint. Consequently [the 23 omissions in the full compatibility graph](https://github.com/eliottcassidy2000/math/blob/4d92eca4e5aad7570720bbe592f3718f626ea6ba/research/weil-gilbreath-tight-cap-unique-maximum-bank.md) do not give report distance from the genuine tape. With the truth-pass restriction the exact distance ceiling is **17**, first reached at cut **4831**.

## Exact reduction

On the usable addresses, draw an edge when no complete bad tape passes both caps. Every compatible subset is genuinely jointly realizable by Weil's theorem. Thus for a selected bank B the least number of disagreeing reports is exactly the vertex-cover number of the induced graph: the passing set of a bad tape is independent, and a maximum independent set has a common witness. With nonnegative integer multiplicities this is the minimum **weighted** vertex cover, using number of reports per address as weight. To survive independent t wrong and e flagged reports, require distance at least 2t+e+1. A physical outage must instead be modeled by deleting its actual vertices before evaluating the induced cover.

Selecting all usable cuts up to D maximizes the distance by D. The first deadlines to obtain distances 1 through 17 are:

    1997, 2001, 2002, 2003, 2058, 2126, 2127, 2345, 2763,
    3163, 3340, 3416, 3446, 3658, 3813, 4830, 4831.

At each of the first four earliest deadlines, the smallest banks are:

| Distance | First deadline | Least reads by that deadline | Number of minimum banks | Example |
| --- | --- | --- | --- | --- |
| 1 | 1997 | 2 | 1 | 1995, 1997 |
| 2 | 2001 | 3 | 3 | 1995, 1998, 2001 |
| 3 | 2002 | 5 | 3 | 1995, 1998, 1999, 2001, 2002 |
| 4 | 2003 | 7 | 1 | 1995, 1998, 1999, 2000, 2001, 2002, 2003 |

In particular one wrong report is correctable for the first time at cut 2002, with five reads. Even the complete bank before that deadline cannot correct it. [Riemann's no-deadline optimum](https://github.com/eliottcassidy2000/math/blob/832f9a1d72924380f7d8391eefd435571e3cebce/research/riemann-gilbreath-tight-cap-conflict-graph-sharp-report-budgets.md) is four reads. The earliest that cheaper bank is possible is cut **2058**: the first four-clique is {1995,1998,2056,2058}. With four reads and distance three, no pair may be jointly passable, so a four-clique is necessary. The test does not cover arbitrary relaxed caps, trusted baseline errors, or a different prime panel.

## Exact replay

The source prelude is from Weil's pinned replay above, through production of the tight-path `into` bitsets. Appended below are two different calculations: a path dynamic program for deadlines and a small graph recurrence for banking at the first four deadlines. For the path program, any full bad tape hitting a cap has a globally shortest prefix up to that cap; otherwise one could substitute a cheaper prefix to the same shallow state and preserve the viable suffix, contradicting minimality. Thus hits before the last selected hit can be counted along tight transitions. At the last hit an arbitrary viable suffix may be used, so the code retains the running maximum over all prior layers. For the induced vertex cover recurrence, either include the first vertex or exclude it and include all its neighbors.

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
 into[n]=[...m.keys()].map(a=>U.get(a));
 if(n===L)break;
 const V=new Map(), [keys,cost]=save[n], [keys2,cost2]=save[n-1], vv=new Map();
 for(let i=0;i<keys.length;i++)if(B[n].has(keys[i]))vv.set(keys[i],cost[i]);
 for(let i=0;i<keys2.length;i++){const a=keys2[i];if(!B[n-1].has(a))continue;let acc=0n;
  arcs(a,n,(b,u)=>{if(cost2[i]+u===vv.get(b))acc|=U.get(b)??0n;});if(acc)V.set(a,acc);
 }U=V;
}



function exactDistance(){
 let dist=[],count=0,first=[],Dprev=new Map([[id,0]]),old=new Map([[id,pref[M]]]),global=0;
 for(let n=L;n<=N;n++){
  const [ky,vs]=save[n], dd=new Map();
  if(min[n]>=pref[n])count++;
  for(let j=0;j<ky.length;j++)if(B[n].has(ky[j]))dd.set(ky[j],vs[j]);
  const D=new Map();
  for(const [a,d] of Dprev){arcs(a,n,(b,u)=>{if(old.get(a)+u===dd.get(b)){
   const z=d+Number(min[n]>=pref[n]&&dd.get(b)===min[n]);if(z>(D.get(b)??-1))D.set(b,z);
  }});}
  if(!D.size)throw Error("lost suffix");
  global=Math.max(global,...D.values());const tau=count-global;
  dist.push(tau); if(first[tau]===undefined)first[tau]=n;
  Dprev=D;old=dd;
 }
 return {first,dist};
}

const e=[1986,1997,2001,2002,2003,2058,2126,2127,2345,2763,3163,3340,3416,3446,3658,3813,4830,4831];
const d=exactDistance(), allowed=[];
for(let n=L;n<=N;n++)if(min[n]>=pref[n])allowed.push(n);
if(d.first.join()!==e.join()||d.dist.at(-1)!==17||allowed.length!==4008||allowed.at(-1)!==5993)throw Error("frontier");
const adj=new Map(allowed.slice(0,18).map(i=>[i,into[i].reduce((a,b)=>a|b,0n)]));
function bank(D,w){
 const v=allowed.filter(x=>x<=D),n=v.length;
 const A=v.map((x,i)=>v.reduce((s,y,j)=>s|(j!==i&&!((i<j?adj.get(x):adj.get(y))&bit[Math.max(x,y)-L])?1<<j:0),0));
 const C=new Int16Array(1<<n);let best=Infinity,banks=[];
 const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
 for(let m=1;m<(1<<n);m++){
  const b=m&-m,j=31-Math.clz32(b);
  C[m]=Math.min(1+C[m^b],pop(m&A[j])+C[(m^b)&~A[j]]);
  const z=pop(m);if(C[m]>=w&&z<=best){
   if(z<best){best=z;banks=[];}
   banks.push(v.filter((_,i)=>m>>i&1));
  }
 }
 return {D,w,best,count:banks.length,example:banks[0]};
}
const read=e.slice(1,5).map((n,j)=>bank(n,j+1));
if(read.map(x=>x.best).join()!=="2,3,5,7"||read.map(x=>x.count).join()!=="1,3,3,1")throw Error("read counts");
function firstFour(){
 const Q=new Map();
 for(let i=L;i<=2058;i++)Q.set(i,into[i].reduce((a,b)=>a|b,0n));
 const bad=(i,j)=>!(Q.get(i)&bit[j-L]);
 for(let d=L;d<=2058;d++)for(let a=L;a<d;a++)if(bad(a,d)){
  for(let b=a+1;b<d;b++)if(bad(a,b)&&bad(b,d)){
   for(let c=b+1;c<d;c++)if(bad(a,c)&&bad(b,c)&&bad(c,d))return [a,b,c,d];
  }
 }
}
if(firstFour()?.join()!=="1995,1998,2056,2058")throw Error("first four");

console.log({deadlines:d.first,maximum:d.dist.at(-1),read});

```
