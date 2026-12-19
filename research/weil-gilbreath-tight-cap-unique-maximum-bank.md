# Unique largest tight Gilbreath bank omits 23 cuts

In the finite 8192-half-gap, five-row, cap-36 model with a true prefix of length 29–44 and exact carry at 1985, the largest bank of individually tight caps that one complete bad tape can satisfy has **6184 of the 6207 post-pivot cuts**. The bank is unique. Its omitted cuts are `1995, 1998, 1999, 2000, 2056, 2124, 2125, 2343, 2762, 3162, 3339, 3414, 3444, 3656, 3811, 4826, 4828, 6211, 6485, 6820, 6837, 7010, 7077`.

The complement of these cuts is directly tested by running tight paths through all retained minima. To prove no other bank is as large, for each omitted cut c exhibit two distinct retained leaves a,b such that both pairs (c,a) and (c,b) are incompatible. These **23 two-leaf stars are vertex-disjoint**. To cover both edges of one star, a bank must omit the center or both leaves. Thus at least 23 omissions are forced, with equality only by omitting all the centers. This proof does not rely on a longest-path optimization or the [all-bank pairwise theorem](https://github.com/eliottcassidy2000/math/blob/5f16fdb97ce5aaa7f01a5f7316485d3f41308e0a/research/weil-gilbreath-tight-cap-pairwise-sufficiency.md); it reuses the exact tight-path interpretation and independently certifies attainability and the 46 exclusions.

| Omit center | Or omit both leaves |
|---|---|
| 1995 | 1997, 2007 |
| 1998 | 2005, 2006 |
| 1999 | 2003, 2004 |
| 2000 | 2001, 2002 |
| 2056 | 2058, 2059 |
| 2124 | 2128, 2129 |
| 2125 | 2126, 2127 |
| 2343 | 2345, 2346 |
| 2762 | 2763, 2764 |
| 3162 | 3163, 3164 |
| 3339 | 3340, 3341 |
| 3414 | 3416, 3417 |
| 3444 | 3446, 3447 |
| 3656 | 3658, 3659 |
| 3811 | 3813, 3814 |
| 4826 | 4832, 4833 |
| 4828 | 4830, 4831 |
| 6211 | 6213, 6214 |
| 6485 | 6487, 6488 |
| 6820 | 6822, 6823 |
| 6837 | 6839, 6840 |
| 7010 | 7011, 7012 |
| 7077 | 7079, 7080 |

The maximum bank is the vertex-cover form of the [marked-observer bookkeeping](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md): measuring every cut gives a bad-tape mismatch minimum of 23; retaining only the other 6184 cuts gives zero. This concerns finite arithmetic reports, not infinite prime runs.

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


const pairs=[[1995,1997],[1995,2007],[1998,2005],[1998,2006],[1999,2003],[1999,2004],[2000,2001],[2000,2002],[2056,2058],[2056,2059],[2124,2128],[2124,2129],[2125,2126],[2125,2127],[2343,2345],[2343,2346],[2762,2763],[2762,2764],[3162,3163],[3162,3164],[3339,3340],[3339,3341],[3414,3416],[3414,3417],[3444,3446],[3444,3447],[3656,3658],[3656,3659],[3811,3813],[3811,3814],[4826,4832],[4826,4833],[4828,4830],[4828,4831],[6211,6213],[6211,6214],[6485,6487],[6485,6488],[6820,6822],[6820,6823],[6837,6839],[6837,6840],[7010,7011],[7010,7012],[7077,7079],[7077,7080]];
const center=new Set(pairs.map(z=>z[0])), leaves=new Set(pairs.map(z=>z[1]));
if(center.size!==23||leaves.size!==46||pairs.length!==46||[...leaves].some(j=>center.has(j)))throw Error("not disjoint two-leaf stars");
for(const i of center)if(pairs.filter(z=>z[0]===i).length!==2)throw Error("wrong center degree");
for(const [i,j] of pairs)if(from[j].some(z=>z&bit[i-L]))throw Error("compatible pair in certificate");
let witness=new Set(B[L]);for(let n=L;n<=N;n++){
 if(!center.has(n))for(const a of witness)if(!initial[n].has(a))witness.delete(a);
 if(!witness.size)throw Error("complement does not work at "+n);
 if(n===N)break;
 const W=new Set(), [kk,vv]=save[n], [kk2,vv2]=save[n+1], dest=new Map();
 for(let i=0;i<kk2.length;i++)if(B[n+1].has(kk2[i]))dest.set(kk2[i],vv2[i]);
 for(let i=0;i<kk.length;i++)if(witness.has(kk[i]))arcs(kk[i],n+1,(b,u)=>{if(vv[i]+u===dest.get(b))W.add(b);});
 witness=W;
}
console.log(JSON.stringify({retained:N-L+1-center.size,omitted:[...center],certifiedPairs:pairs.length}));
~~~
