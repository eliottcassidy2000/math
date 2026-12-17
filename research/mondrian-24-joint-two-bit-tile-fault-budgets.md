# Joint two-bit tile reads restore fault correction on the 24-piece contact graph

The [first-bit graph model](https://github.com/eliottcassidy2000/abstract-structures/blob/53d0383b7f57aa1821f61af196c9949e9852c7c6/research/mondrian-24-two-axis-parity-sieve-and-sharp-reads.md) gives 195 possible parity placements. The [second-bit-only observer](https://github.com/eliottcassidy2000/abstract-structures/blob/c9cc16e6807864163a82c0e2e62f1dbca4569de6/research/mondrian-24-second-bit-lifts-and-exact-clean-banks.md) cannot correct even one fault because there is a rival at distance one. Here each queried tile reports the full **pair of mod-four residues**, width and half-height together. A single arbitrary wrong report can change the entire pair. These are fixed banks certifying the published target, against the whole stated rival class, not uniform decoders for arbitrary targets.

| Target | Clean | One flagged erasure | One arbitrary wrong report |
|---|---:|---:|---:|
| Published parity placement, lift not required | 3 | 5 | **8** |
| Published exact mod-four placement | **9** | **12** | **19** |
| Exact mod-four placement with published parity supplied in advance | **9** | **12** | **19** |

For the parity target the only two optimal one-error banks are {1,2,3,12,13,15,18,23} and {1,3,12,13,15,18,23,24}. Thus observing both bits saves one read over the [nine-read first-bit one-error bank](https://github.com/eliottcassidy2000/abstract-structures/blob/53d0383b7f57aa1821f61af196c9949e9852c7c6/research/mondrian-24-two-axis-parity-sieve-and-sharp-reads.md). It saves no reads for clean or erasure parity certification. For the full target it reduces the clean second-bit-only cost from eleven to nine, and makes fault correction possible.

**Why known parity does not help the exact target.** The unrestricted full-target model has 73,348 distinct nonempty rival tile-disagreement masks. The known-parity family has 44,399. Nevertheless they have *the same 141 inclusion-minimal masks*, exactly, not merely the same count. For any choice of tile bank, being a multihitting set for the smaller family is equivalent to being one for the full family. Thus parity side information cannot save fixed queries for any allowed target fault distance in this observer. The published placement has distance three from its closest same-parity rival. By contrast, relative to the parity target any rival must change parity and has whole-record distance at least four. These are separate rival sets.

**Replay.** Use the exact terminal-fixed contact coordinates and the inherited lift enumerator. For each lift the tiles that differ in the full mod-four record are the union of the two second-bit disagreement masks and the two first-bit disagreement masks. Discard same-parity rivals for the parity target, and discard parity-changing rivals for the conditioned full target. Remove the target itself. Inclusion-minimal masks suffice for every distance threshold. A bank must meet every mask in at least one position clean, at least two with one erasure, or at least three with one wrong report: the thresholds follow by making two explanations agree on the remaining transcript when they differ in too few places. The search branches on a deficient mask; every valid completion must add a bit there. The indicated example banks and counts are replayed below.

Three connections from the atlas: [binary-head normalization](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a49ca7b03d5aa9528cc67e023855599b47d1cd0b/notes/etale-product-trace-fault-banks-and-normalization-tax.md) distinguishes corruption of a whole report from individual scalars; [sparse contact multicovers](https://github.com/eliottcassidy2000/math/blob/c41552aa9111869224b2988705f389b18d398ee0/research/gauss_gilbreath_one_zero_bank_adaptive_recovery_all_budgets_20261214.md) require keeping the physical sets of disagreements rather than just their counts; the [first mod-512 obstruction](https://github.com/eliottcassidy2000/math/blob/a476baca43f1818e106ae50a7506946ad6cd4d89/research/mondrian-24-first-dyadic-parity-obstruction-mod512.md) changes **which worlds are admitted**, not which digits of a mod-four world are read. No assertion about real tiling realizability or global Mondrian minima is needed.

```js
const check=(mode)=>{const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const bit=j=>1<<(j-1);
const mask=A=>A.reduce((m,j)=>m|bit(j),0);
function pop(m){let n=0;for(;m;m&=m-1)n++;return n}
function even(G,S){
 const P=new Set;
 for(const [i,[u,v]] of G.entries())if(S&(1<<i))
   for(const x of [u,v]) P.has(x)?P.delete(x):P.add(x);
 return !P.size;
}
function supports(P,F,size){
 const a=vertices(P), E=P.map(e=>e.map(x=>a.indexOf(x))), out=[];
 for(let p=0;p<1<<(a.length-2);p++){
  const P0=p<<1; let s=0;
  for(const [i,[u,v]] of E.entries())if(((P0>>u)^(P0>>v))&1)s|=1<<i;
  if(pop(s)===size&&even(F,s))out.push(s);
 }
 return out;
}
const W=supports(V,H,4), Y=supports(H,V,6);
const pairs=W.flatMap(w=>Y.filter(y=>!(w&y)).map(y=>[w,y]));
const mod=(x,m)=>(x%m+m)%m;
const setup=G=>{const P=vertices(G);return G.map(([l,r])=>[P.indexOf(l),P.indexOf(r)]);};
function extend(G,J,S,depth,max=Infinity){
 const V0=vertices(G),V1=vertices(J),A=setup(G),B=setup(J),d=2**(depth-1),m=d*2,out=[];
 const target=mod(V0.at(-1),m), flow=mod(V1.at(-1),m); 
 // The caller supplies normalized coordinates for the height graphs.
 for(const p of S)for(let k=0;k<1<<(V0.length-2);k++){
 const q=p.map((x,i)=>i===V0.length-1?target:i===0?0:x+d*(k>>(i-1)&1));
 const r=A.map(([i,j])=>mod(q[j]-q[i],m));const bal=Array(V1.length).fill(0);
 for(let i=0;i<B.length;i++){bal[B[i][0]]+=r[i];bal[B[i][1]]-=r[i];}
 if(bal.every((x,i)=>mod(x,m)===(i===0?flow:i===V1.length-1?mod(-flow,m):0))){out.push({q,r});if(out.length>=max)return out;}
 }return out;
}
const HH=H.map(a=>a.map(v=>v/2));
function fromSupports(G, ss){
 const n=vertices(G).length,B=setup(G);return ss.map(s=>{
 const p=Array(n).fill(null);p[0]=0;for(let j=0;j<n;j++)for(let i=0;i<B.length;i++){const [u,v]=B[i],z=s>>i&1;if(p[u]!==null)p[v]=p[u]^z;else if(p[v]!==null)p[u]=p[v]^z;}
 return p;});
}

const A=fromSupports(V,W), B=fromSupports(HH,Y);
const X=extend(V,HH,A,2), Z=extend(HH,V,B,2);
const flags=r=>[r.reduce((s,x,i)=>s|((x&1)<<i),0),r.reduce((s,x,i)=>s|((x===0?1:0)<<i),0)];
function counts(Q){const f=new Map();for(const {r} of Q){const [p,z]=flags(r),d=f.get(p)||new Map();d.set(z,(d.get(z)||0)+1);f.set(p,d);}return f;}

const target2w=V.reduce((s,[i,j],k)=>s|((((j-i)>>1)&1)<<k),0),target2h=HH.reduce((s,[i,j],k)=>s|((((j-i)>>1)&1)<<k),0);
const hx=r=>r.reduce((s,x,k)=>s|((x>>1)<<k),0);
function group(Q,T){const f=new Map();for(const {r} of Q){const [p,z]=flags(r),d=f.get(p)||[];d.push([z,hx(r)^T]);f.set(p,d);}return f;}
const GX=group(X,target2w),GY=group(Z,target2h),B0=new Uint8Array(1<<24);let sum=0,zero=0,nuniq=0;
for(const [w,C] of GX)for(const [h,D] of GY)if(!(w&h)){
const pdelta=(w^mask([11,12,14,18]))|(h^mask([1,2,3,20,23,24]));if((mode===1&&!pdelta)||(mode===2&&pdelta))continue;const c=C.filter(([z])=>(z&h)===h),d=D.filter(([z])=>(z&w)===w);
for(const [,M] of c)for(const [,N] of d){const z=M|N|pdelta;sum++;if(!z)zero++;else if(!B0[z]){B0[z]=1;nuniq++;}}
}
const bins=Array.from({length:25},()=>[]);for(let j=1;j<B0.length;j++)if(B0[j])bins[pop(j)].push(j);
const small=[];for(const L of bins)for(const z of L)if(!small.some(j=>(j&z)===j))small.push(z);
const budgets=[],banksWorst=[];
for(const req of [1,2,3].filter(r=>r<=bins.findIndex(a=>a.length)))for(let lim=req;lim<=24;lim++){
 const seen=new Set(),hits=new Set();
 function dfs(m,left){if(seen.has(m))return;seen.add(m);let z=small.find(x=>pop(x&m)<req);if(z===undefined){hits.add(m);return;}if(req-pop(z&m)>left)return;
  z&=~m;for(;z;z&=z-1)dfs(m|(z&-z),left-1);
 }
 dfs(0,lim);if(hits.size){if(mode===1&&req===3) for(const h of hits) banksWorst.push(Array.from({length:24},(_,i)=>i+1).filter(j=>h&bit(j))); budgets.push([req,lim,hits.size,Array.from({length:24},(_,i)=>i+1).filter(j=>hits.values().next().value&bit(j))]);break;}
}
return {sum,zero,nuniq,minDistance:bins.findIndex(a=>a.length),small:small.sort((a,b)=>a-b),budgets,banksWorst};
};

const [a,b,c]=[0,1,2].map(check);
if(a.sum!==9109504||a.zero!==1||a.nuniq!==73348||a.minDistance!==3||
   b.sum!==9043968||b.zero!==0||b.nuniq!==44766||b.minDistance!==4||
   c.sum!==65536||c.zero!==1||c.nuniq!==44399||c.minDistance!==3||
   a.small.length!==141||b.small.length!==43||JSON.stringify(a.small)!==JSON.stringify(c.small)||
   String(a.budgets.map(x=>x[1]))!=="9,12,19"||String(a.budgets.map(x=>x[2]))!=="3072,10,11"||
   String(b.budgets.map(x=>x[1]))!=="3,5,8"||String(b.budgets.map(x=>x[2]))!=="26,2,2")
 throw Error("joint census");
console.log(a.budgets,b.budgets,b.banksWorst,c.budgets);
```
