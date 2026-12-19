# Pairwise compatibility suffices for every tight-cap bank at the 1985 pivot

In the finite 8192-half-gap, five-row, cap-36 model, fix the exact carry at 1985 and a true prefix of length 29–44. Use, at each selected later cut, the least upper endpoint cap attainable by any complete bad tape. **A set of such caps admits a common full bad tape if and only if all of its pairs do.** Equivalently the 98,074 incompatible pairs previously counted are all minimal obstructions. This closes [the pair and triple classification](https://github.com/eliottcassidy2000/math/blob/b674d7e28980b7917faddfcf5e18e672fec56c0e/research/weil-gilbreath-tight-caps-no-three-way-obstruction.md) for arbitrary bank size at those individually tight thresholds. It does not say that pairs suffice for arbitrary relaxed thresholds or other panels.

## Why only 47 compressed cases suffice

The exact model gives 23 ambiguous cuts (ones with multiple shallow states attaining the same cut minimum). Suppose a minimal obstruction has at least three cuts. Every interior cut of that obstruction must be ambiguous. Otherwise, delete everything to the right of that cut for one proper feasible subbank, and everything to the left for a second. The two witness paths have the same state and cumulative endpoint at the shared cut; splicing them yields a common witness, a contradiction. This makes the [marked-carrier test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) a reduction for banks of every size, not just triples.

Use the previously established tight shortest-path DAG on full-suffix-supported states. Between shortest-mark states it preserves both marked costs. Fix a potential first cut i, and pick an ambiguous second cut j compatible with i. Store (j,S,K), where S is the subset of j's minimizing states reachable along tight paths observing all cuts already chosen. K is the set of later cuts separately compatible with every cut already chosen. Start S from pair-specific reachability, and K by intersecting the pairwise future sets of i and j.

At each step:
1. The union of the future sets of the states in S is the set of possible terminal cuts. If K contains something outside that union, the selected prefix and this extra cut form a pairwise-compatible obstruction.
2. Otherwise each possible next ambiguous cut in K gives a new S by transferring through the tight DAG and a new K by intersection with its own pairwise future. Keep only cuts beyond that new address.
3. Identical records are interchangeable: both the obstruction check and all transitions use only (j,S,K).

The replay starts at **73,268** eligible first/second pairs, visits **47 distinct records**, and finds no obstruction. The state-specific transfers among ambiguous marks use a separate bitset registry from the cut-level pair tests. The two levels cannot be identified, since equality of endpoint alone is not the shallow state.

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

const ids=new Map(), T=[], trans=new Map(), unionQ=into.map(arr=>arr.reduce((a,b)=>a|b));
for(const n of multi){
 const a=new Map();for(const s of initial[n].keys()){a.set(s,T.length);T.push([n,s]);}ids.set(n,a);
}
let V=new Map();
for(let n=L;n<=N;n++){
 for(const [a,g] of ids.get(n)??[]){trans.set(g,V.get(a)??0n);V.set(a,(V.get(a)??0n)|(1n<<BigInt(g)));}
 if(n===N)break;
 const W=new Map(), [kk,vv]=save[n], [k2,v2]=save[n+1], dest=new Map();
 for(let i=0;i<k2.length;i++)if(B[n+1].has(k2[i]))dest.set(k2[i],v2[i]);
 for(let i=0;i<kk.length;i++){const a=kk[i],g=V.get(a);if(g)arcs(a,n+1,(b,u)=>{if(vv[i]+u===dest.get(b))W.set(b,(W.get(b)??0n)|g);});}
 V=W;
}
const positions=multi.map(n=>[...ids.get(n).values()]), memo=multi.map(()=>new Set());
let nodes=0, duplicate=0, leftEdges=0, best=null;
function walk(v,S,K,path){
 const j=multi[v];K &= -bit[j-L+1];
 const enc=K*8n+BigInt(S);
 if(memo[v].has(enc)){duplicate++;return;}memo[v].add(enc);nodes++;
 let Q=0n;for(let z=0;z<positions[v].length;z++)if(S>>z&1)Q|=into[j][z];
 let fail=K&~Q;
 if(fail){best=[...path,L+(fail&(-fail)).toString(2).length-1];return;}
 let last=0n; for(let z=0;z<positions[v].length;z++)if(S>>z&1)last|=1n<<BigInt(positions[v][z]);
 for(let w=v+1;w<multi.length;w++){
  const k=multi[w];if(!(K&bit[k-L]))continue;
  let R=0;for(let z=0;z<positions[w].length;z++)if(trans.get(positions[w][z])&last)R|=1<<z;
  if(!R)throw Error("would already fail");
  walk(w,R,K&unionQ[k],[...path,k]);if(best)return;
 }
}
for(let i=L;i<N&&!best;i++){
 const K=unionQ[i];
 for(let v=0;v<multi.length;v++){const j=multi[v];if(j<=i||!(K&bit[j-L]))continue;
  let R=0;for(let z=0;z<positions[v].length;z++)if(from[j][z]&bit[i-L])R|=1<<z;
  if(!R)throw Error("pair mismatch");
  leftEdges++;
  walk(v,R,K&unionQ[j],[i,j]);if(best)break;
 }
}
if(best||nodes!==47||leftEdges!==73268||T.length!==47)throw Error("unexpected frontier");
console.log(JSON.stringify({obstruction:best,nodes,duplicate,leftEdges,widths:memo.map(s=>s.size)}));

~~~
