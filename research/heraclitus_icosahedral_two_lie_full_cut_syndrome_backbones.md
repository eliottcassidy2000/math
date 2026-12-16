# Two lies on raw icosahedral edges: full recovery also takes 18G+3 reads

In the [raw-edge detection model](https://github.com/eliottcassidy2000/math/blob/b5f747df927216e72c3ca57fa8e5000ba30c2f38/research/heraclitus_icosahedral_cut_two_bad_reads_exact_many_bands.md), one of G icosahedral boards can carry an arbitrary vertex cut, or every board can be zero. A reported edge can lie twice in total, with no rereads. This upgrades detection and band location to **recovery of the whole cut**, up to complement of its vertex labels. The exact budgets are still 30G fixed and **18G+3 adaptive** for every G≥1. The bridge suggested after the [Petersen recovery result](https://github.com/eliottcassidy2000/math/blob/feed60882e66f027c56ea5ba6be53a512757bd9d/research/moore-physical-cut-exact-band-and-full-petersen-recovery.md) is a seven-bit cycle syndrome, but one must switch backbones: the original detection backbone can need **four** follow-up reads for reconstruction.

## The cycle ledger

For a cubic three-edge-connected spanning subgraph H, choose a rooted spanning tree. A word on its 18 edges extends as a cut iff the seven fundamental cycle parities are all zero. The 19 error masks of weight zero or one and 153 masks of weight two fall into syndrome classes. Given an observed word y, compatible error masks are exactly those in its class. Subtract the error mask and reconstruct by tree integration. Record the resulting 12 bits on the unused edges and the leftover error budget 2−|error|. This ledger replaces an enumeration of all cuts.

Outcomes within one syndrome class differ only by translation by a true cut. More precisely, integrating along the tree defines a linear map R from H-read words to chords outside H. The candidates for y are R(y) xor R(error), with their stated residual budgets, and the common translation R(y) can be removed from every further response. Thus a single local decision tree for a syndrome works for every observed y of that class. Multiplicity gives the roster size; the actual projected masks tell which physical read can separate it.

In the old detection backbone, with breadth-first tree and chords ordered by H index as below, syndrome 68 has six candidates, five with no lies left and one with one left. Its minimax follow-up costs four. In the replacement H below, the exact distribution of local follow-up depths over its 88 nonempty syndromes is **36, 29, 5, 18** for depths 0,1,2,3. Over all cubic spanning subgraphs, there are 2,780 labeled subgraphs, 2,030 three-edge-connected, and 28 isomorphism orbits of those under all 120 ambient symmetries. Exactly **24** of the 28 orbits attain three follow-up reads; four cost four.

## Cross-board lift and optimality

Read the faster backbone on every board. Distinct nonzero candidates supported in different boards have H-distance at least six, since each cut meets its own H in at least three edges. Thus at most one board can support a feasible nonzero candidate within distance two of the received word; it can be found by the syndrome ledgers and the reported positives outside the board. If none does, the input is zero. Otherwise run the local full-recovery policy on that board, allowing even all two lies there. The result gives the rooted vertex labeling and hence the whole cut; the other boards are zero by the promise. This proves 18G+3, and the detection lower bound already proves that no full recovery can be cheaper. Full raw edges give fixed recovery because the minimum cut has size five. The earlier fixed detection lower bound shows that no edge can be dropped.

## Exact replay

Number edges as in the detection proof. For each syndrome, retain candidates compatible with the observed responses on queried unused edges. Stop at one remaining vertex labeling; since a distinct pair of original labelings starts with projected H-distance plus unused-edge distance at least five, they cannot survive all reads. The minimax recursion tries every unused edge and checks both outcomes. Ambient graph permutations preserve extra budgets; enumerate all automorphisms directly. Node.js:

```js
const E=[];
for(let i=0;i<5;i++) E.push([0,1+i],[11,6+i],[1+i,1+(i+1)%5],
  [6+i,6+(i+1)%5],[1+i,6+i],[1+i,6+(i+4)%5]);
const old=[0,1,2,3,4,6,7,8,9,14,15,16,18,20,21,25,28,29];
const fast=[0,1,2,3,4,6,7,8,9,14,15,16,20,21,22,24,25,28];
const mask=L=>L.reduce((m,i)=>m|(1<<i),0);
const cuts=Array.from({length:2047},(_,i)=>E.reduce((m,[u,v],j)=>m|((((i+1)>>u^(i+1)>>v)&1)<<j),0));
const PC=new Uint8Array(1<<15);
for(let i=1;i<PC.length;i++)PC[i]=PC[i>>1]+(i&1);
const pc=m=>PC[m&32767]+PC[m>>>15];
function audit(H){
 const M=E.map((_,i)=>i).filter(i=>!H.includes(i)), A=Array.from({length:12},()=>[]);
 H.forEach((i,j)=>{const[a,b]=E[i];A[a].push([b,j]);A[b].push([a,j]);});
 const T=[], todo=[0], seen=new Set(todo);
 while(todo.length){const a=todo.shift();for(const [b,j] of A[a])if(!seen.has(b)){
  seen.add(b);todo.push(b);T.push([a,b,j]);}}
 const Q=H.map((_,j)=>j).filter(j=>!T.some(r=>r[2]===j));
 if(T.length!==11||Q.length!==7)throw Error("tree");
 const buckets=Array.from({length:128},()=>[]);
 function add(w,k){
  const x=new Uint8Array(12);for(const [a,b,j] of T)x[b]=x[a]^(w>>j&1);
  const s=Q.reduce((m,j,l)=>{const[a,b]=E[H[j]];return m|((x[a]^x[b]^(w>>j&1))<<l);},0);
  const c=M.reduce((m,i,l)=>{const[a,b]=E[i];return m|((x[a]^x[b])<<l);},0);
  buckets[s].push([c,2-k]);
 }
 add(0,0);for(let j=0;j<18;j++){add(1<<j,1);for(let k=0;k<j;k++)add((1<<j)|(1<<k),2);}
 const hist=[0,0,0,0,0], depth=[];
 for(const [s,C] of buckets.entries()){if(!C.length)continue;
  const memo=new Map();
  function win(q,y,k){
   let n=0;for(const [c,e] of C)if(PC[(q&c)^y]<=e&&++n===2)break;
   if(n<2)return true;if(!k)return false;
   const key=k+16*(q+4096*y);
   if(memo.has(key))return memo.get(key);
   let ok=false;
   for(let j=0;j<12&&!ok;j++){const b=1<<j;if(!(q&b))ok=win(q|b,y,k-1)&&win(q|b,y|b,k-1);}
   memo.set(key,ok);return ok;
  }
  let k=0;while(k<12&&!win(0,0,k))k++;
  if(k>4)throw Error("depth");hist[k]++;depth[s]=k;
 }
 return [hist,depth];
}
const [h0,d0]=audit(old),[h1]=audit(fast);
if(String(h0)!=="35,22,9,17,1"||d0[68]!==4||String(h1)!=="36,29,5,18,0")throw Error("specific backbone");

const adj=Array.from({length:12},()=>Array(12).fill(-1));
E.forEach(([a,b],i)=>adj[a][b]=adj[b][a]=i);
const aut=[],p=[],on=new Uint8Array(12);
function order(j){
 if(j===12){aut.push(E.map(([a,b])=>adj[p[a]][p[b]]));return;}
 for(let k=0;k<12;k++)if(!on[k]&&p.slice(0,j).every((v,i)=>(adj[i][j]>=0)===(adj[v][k]>=0))){
  on[k]=1;p[j]=k;order(j+1);on[k]=0;
 }
}
order(0);
const deg=new Uint8Array(12),left=new Uint8Array(12).fill(5),marked=new Set(),reps=[];
let raw=0,valid=0;
function choose(i,m){
 if(i===30){
  raw++;if(cuts.some(c=>pc(c&m)<3))return;valid++;if(marked.has(m))return;
  reps.push(m);for(const g of aut){
   let n=0;for(let j=0;j<30;j++)if(m>>j&1)n|=1<<g[j];marked.add(n);
  }return;
 }
 const[a,b]=E[i];left[a]--;left[b]--;
 if(deg[a]<3&&deg[b]<3&&deg[a]+1+left[a]>=3&&deg[b]+1+left[b]>=3){
  deg[a]++;deg[b]++;choose(i+1,m|(1<<i));deg[a]--;deg[b]--;
 }
 if(deg[a]+left[a]>=3&&deg[b]+left[b]>=3)choose(i+1,m);
 left[a]++;left[b]++;
}
choose(0,0);
const bad=reps.filter(m=>audit(E.map((_,i)=>i).filter(i=>m>>i&1))[0][4]).length;
if(aut.length!==120||raw!==2780||valid!==2030||reps.length!==28||bad!==4||
 !reps.includes(mask(fast)))throw Error("orbit census");
console.log(h0,h1,{raw,valid,orbits:reps.length,bad});
```

These prices apply to physical icosahedral edge reports. Arbitrary path XORs, pooled syndromes charged as single reads, simultaneous face errors, and literal multiplication-table cells have different permitted queries. No assertion about a Moore-57 graph or Collatz descent follows.
