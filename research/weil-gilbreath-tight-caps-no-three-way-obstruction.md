# No genuinely three-way obstruction for individually tight Gilbreath endpoint caps

Fix the exact 1985 carry in the 8192-half-gap, five-row, cap-36 panel and a true prefix of length 29–44. At each later cut use the smallest upper endpoint cap admitting any complete bad tape. [Some pairs are incompatible](https://github.com/eliottcassidy2000/math/blob/83a3c03fbdb71a72ad52983075045ed513c4d8eb/research/weil-gilbreath-carry-tolerance-first-incompatible-pair.md): there are exactly **98,074** such pairs among 19,260,321. But **every triple with three compatible pairs admits a common complete bad tape**. Arbitrary looser cap choices, and minimal obstructions of order four or greater, are not covered.

Only 23 of the 6207 cuts have more than one shallow state at the exact minimum: 22 have two and cut 6212 has three. With a unique middle state, compatibility of the two adjacent pairs already proves the triple by splicing at that exact state and carry. This is the marked version of the [archive's carrier/observer distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md): two reports of a cut can certify a splice only if they reach the same carrier, not just the same endpoint.

## Exact test at ambiguous middle cuts

Keep every state with a full suffix and label it with the least cumulative half-gap cost to reach it. An edge is tight if the difference between these labels equals its half-gap cost. Every history that reaches the minimum of any cut uses only tight edges up to that cut. Otherwise a cheaper prefix could be spliced at the nonminimal state, lowering the final endpoint. Conversely a path on tight edges from one marked minimum state to another preserves both endpoint minima, and its final state can complete the tape.

For each minimum state b at a middle cut j, store the sets P(b) and Q(b) of earlier and later minimum cuts reachable by tight paths into and out of b. For a fixed later cut k, the earlier cuts i compatible separately with j and k are the intersection of the predecessors of k with the union of the P(b), provided at least one Q(b) contains k. Remove the P(b) for those b whose Q(b) contains k: exactly the genuine three-way obstructions remain. The bitset replay finds this remainder empty at all 23 ambiguous middle cuts. Pair counts are computed from the same DAG. This is a finite arithmetic certificate, not a prime-gap theorem.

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
 if(m.size>1)into[n]=[...m.keys()].map(a=>U.get(a));
 if(n===L)break;
 const V=new Map(), [keys,cost]=save[n], [keys2,cost2]=save[n-1], vv=new Map();
 for(let i=0;i<keys.length;i++)if(B[n].has(keys[i]))vv.set(keys[i],cost[i]);
 for(let i=0;i<keys2.length;i++){const a=keys2[i];if(!B[n-1].has(a))continue;let acc=0n;
  arcs(a,n,(b,u)=>{if(cost2[i]+u===vv.get(b))acc|=U.get(b)??0n;});if(acc)V.set(a,acc);
 }U=V;
}
const triple=[];
for(const j of multi){
 const P=from[j], Q=into[j], q=Q.reduce((a,b)=>a|b), p=P.reduce((a,b)=>a|b);
 for(let k=j+1;k<=N;k++){
  if(!(q&bit[k-L]))continue;
  const inK=from[k].reduce((a,b)=>a|b);
  let forb=p&inK;for(let z=0;z<Q.length;z++)if(Q[z]&bit[k-L])forb&=~P[z];
  forb&=bit[j-L]-1n;
  if(forb)triple.push([L+(forb&(-forb)).toString(2).length-1,j,k,forb.toString(2).replaceAll("0","").length]);
 }
}
triple.sort((a,b)=>a[2]-b[2]||a[1]-b[1]||a[0]-b[0]);

const pairCount=from.slice(L).reduce((t,group)=>t+group.reduce((a,b)=>a|b).toString(2).replaceAll("0","").length-1,0);
const no=triple.reduce((a,b)=>a+b[3],0), width=multi.map(j=>[j,initial[j].size]);
if(no!==0||width.length!==23||width.filter(z=>z[1]===3).map(z=>z[0]).join()!=="6212")throw Error("unexpected triple census");
console.log(JSON.stringify({pairCount,incompatible:(N-L+1)*(N-L)/2-pairCount,no,width}));
~~~
