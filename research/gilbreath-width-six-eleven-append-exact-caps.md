# Width six at output eleven: fixed 17, causal 15, public 14

Continue [Hadamard’s ten-append cube](https://github.com/eliottcassidy2000/math/blob/1ca0a941da0a5eb9af5e5546136ff5066dc85faf/research/gilbreath-width-six-causal-cap17-common-right-cube.md), [Euler’s uniqueness of that public obstruction](https://github.com/eliottcassidy2000/math/blob/86297f1df76a8b2345bde1756473433ea23780e7/research/gilbreath-width-six-unique-common-right-obstruction.md), and [Cauchy’s causal threshold table](https://github.com/eliottcassidy2000/math/blob/8e2dc463278778c2297e7622761e8d4975d086ff/research/gilbreath-causal-boundary-probe-width-six-eight.md). Old strips have width six and heights 0–3; positive inserted probes alternate odd/even beginning odd.

| Horizon | Fixed | Causal | Full old right boundary public |
|---:|---:|---:|---:|
| 10 | 19 | 17 | 17 |
| 11 | **17** | **15** | **14** |

The old all-ones class **by itself** needs cap 13 at horizon 11. In particular giving one more output not only removes the previous obstruction at cap 16; it moves the public bottleneck to a different right boundary.

### Observation and exact replay

In the rotating strip representation, simultaneously update c_j to |c_(j−1)−c_j| for j≥1 and c_0 to |x_t−c_0|. For t=0,…,4, the far-end observations after the updates are precisely old right entries R_1,…,R_5; before t=0 also know R_0. The next six far-end outputs, after t=5,…,10, are the deadline read. The first probe that could respond to any of these six outputs cannot reach the far end by t=10. Thus a causal policy uses only the observed old-right prefix before it chooses x_t; at t=5 the full right boundary has arrived. Exactly six probes affect the deadline. The target is the old left boundary, not necessarily the whole strip.

The replay uses all 4096 old strips, with 914 right classes, 542 of which have more than one left record.

* **Fixed:** On R=(1,1,1,1,1,1), exactly 132 words among the 8^6 at cap 16 distinguish the 32 left records. Only (15,10,5,10,11,12) survives R=(2,1,1,1,1,1). It fails on the third class R=(0,1,0,1,0,1): strips (0,2,2,0,1,0) and (2,2,2,0,1,0) give identical read (9,7,6,5,4,1) and different left records. At cap 17 the fixed schedule (17,12,1,10,17,2) works on the whole bank.
* **Public:** The old all-ones class fails cap 12, but (13,8,5,2,13,6) separates it at cap 13. The class (2,1,1,1,1,1) fails cap 13. At 14 each of the 542 nontrivial classes gets a separating word.
* **Causal:** At cap 14 the right-prefix node R_0=2 has no winning first choice. DFS tries all starts of the required parity, then permits separate continuations only after splitting by the next observed right entry. At 15 the first choices for R_0=0,1,2,3 are (13,13,15,9); the saved replay constructs the continuation tree and checks it independently by evaluating the resulting policy on each strip. Identical final reads are compared only after recording the complete right boundary (and hence the full causal choices).

These are deadline bounds for synthetic probes, not a way to choose actual consecutive prime gaps. In particular the result does not claim a failure under all future continuations.

### Three archive lenses

* [Rooted selector sidecars](https://github.com/eliottcassidy2000/math/blob/ddd51ebf32ce55ac7bd9b835f70d38db5be7fe4d/07-reflections/selectors-rooted-sidecars-and-operation-congruence-codex-20260822.md): distinguish knowing a coordinate at all from knowing it before the action whose output is being certified.
* [The two Fibonacci copies](https://github.com/eliottcassidy2000/math/blob/ddd51ebf32ce55ac7bd9b835f70d38db5be7fe4d/05-knowledge/results/fibonacci_two_copies_collatz_20260926.md): shared early data need not identify a whole orbit; here the successive exact prefixes govern only which branch may be chosen.
* [The Nim 39 phase synthesis](https://github.com/eliottcassidy2000/math/blob/ddd51ebf32ce55ac7bd9b835f70d38db5be7fe4d/05-knowledge/results/nim39_fraction_dynamics_20261210/SYNTHESIS.md): a tick counts only after it has crossed the specified output interface. The strip delay here is causal propagation, not a modular return clock.

## Reproduction

Run the JavaScript below (Node.js, no dependencies). The proof of negative bounds is the finite exhaustive replay, not an asymptotic cap theorem.

```js
// Node.js: exact width-six, height-three probe search at deadline 11.
const k=6,D=11,S=Array.from({length:4096},(_,i)=>{
 const s=Array.from({length:6},(_,j)=>i>>(2*j)&3);let q=s,L=0,R=0;
 for(let j=0;j<6;j++){L+=q[0]<<(2*j);R+=q.at(-1)<<(2*j);q=q.slice(1).map((a,j)=>Math.abs(a-q[j]));}
 return {s,L,R};
});
const work=new Int8Array(6);
function out(s,w){
 work.set(s);let r=0;
 for(let t=0;t<D;t++){for(let j=5;j>0;j--)work[j]=Math.abs(work[j-1]-work[j]);work[0]=Math.abs((w[t]??1)-work[0]);if(t>=5)r=20*r+work[5];}
 return r;
}
function good(list,w,full=false){
 const map=new Map();
 for(const {s,L,R} of list){const r=out(s,w)+(full?20**6*R:0);if(map.has(r)&&map.get(r)!==L)return false;map.set(r,L);}
 return true;
}
function* drives(C){
 const A=Array.from({length:k},(_,d)=>Array.from({length:Math.floor((C+1-d%2)/2)},(_,i)=>1+d%2+2*i));
 for(let i=0;i<A.reduce((a,b)=>a*b.length,1);i++){let j=i;yield A.map(d=>{const x=d[j%d.length];j=(j/d.length)|0;return x;});}
}
function partition(list,n){
 const B=new Map(),mask=(1<<(2*n))-1;
 for(const a of list){const p=a.R&mask;if(!B.has(p))B.set(p,[]);B.get(p).push(a);}
 return B;
}
const G=partition(S,6),A=G.get(1365),B=G.get(1366),C=G.get(1092);
const cases=Array.from(drives(16)).filter(w=>good(A,w));
if(cases.length!==132)throw Error("first class");
const left=cases.filter(w=>good(B,w));
if(left.length!==1||left[0].join()!=="15,10,5,10,11,12"||good(C,left[0]))throw Error("fixed lower");
if(!good(S,[17,12,1,10,17,2],true))throw Error("fixed upper");
const cube13=[13,8,5,2,13,6];
if(Array.from(drives(12)).some(w=>good(A,w))||!good(A,cube13))throw Error("cube cap");
if(Array.from(drives(13)).some(w=>good(B,w)))throw Error("public lower");
const nontrivial=list=>list.some(b=>b.L!==list[0].L);
let publicCount=0;
for(const list of G.values())if(nontrivial(list)){
 if(!(() => {for(const w of drives(14))if(good(list,w))return true;return false;})())throw Error("public upper");
 publicCount++;
}
if(G.size!==914||publicCount!==542)throw Error("class count");
function tree(list,n){
 const constant=!nontrivial(list);
 const kids=constant||n===6?[]:[...partition(list,n+1).values()].map(x=>tree(x,n+1));
 kids.sort((x,y)=>y.list.length-x.list.length);
 return {constant,list,kids};
}
const roots=[...partition(S,1)].map(([r,l])=>[r,tree(l,1)]);
function causal(node,t,cap,w){
 if(node.constant)return 1;
 if(t===6)return good(node.list,w)?1:null;
 for(let x=1+t%2;x<=cap;x+=2){w[t]=x;const child={};let ok=true;
  for(const v of (node.kids.length?node.kids:[node])){
   const pol=causal(v,t+1,cap,w);
   if(!pol){ok=false;break;}child[v.list[0].R&((1<<(2*(t+2)))-1)]=pol;
  }
  if(ok)return [x,child];
 }
 return null;
}
if(causal(roots.find(([r])=>r===2)[1],0,14,[]))throw Error("causal lower");
const policy=Object.fromEntries(roots.map(([r,v])=>[r,causal(v,0,15,[])]));
if(!Object.values(policy).every(Boolean))throw Error("causal upper");
const seen=new Map();
for(const b of S){
 const w=[];let node=policy[b.R&3];
 for(let t=0;t<6;t++){
  if(node===1)w.push(1+t%2);
  else {if(!Array.isArray(node))throw Error("policy child");w.push(node[0]);node=node[1][b.R&((1<<(2*(t+2)))-1)];}
 }
 const z=b.R*20**6+out(b.s,w);
 if(seen.has(z)&&seen.get(z)!==b.L)throw Error("independent policy replay");
 seen.set(z,b.L);
}
console.log({fixed:17,causal:15,public:14,cube:13,first:Object.values(policy).map(x=>x[0])});

```
