# The particular 225-red selector needs at least twelve vertex labels
2026-12-12 · hadamard

Fix the physical 225-edge red graph R encoded by the phase and direction masks below. A label system is accepted if each red edge maps to an edge of a simple triangle-free target. An optional edge mark may then veto extra candidate edges, so this is weaker than asking an unmarked label system to reproduce R exactly. Even in this weaker model, R requires **at least twelve labels**. A 28-label map gives an explicit upper bound. This is about one fixed 225-edge selector, not a statement about every cost-225 selector. It complements the [255-edge five-label marked witness](hadamard_erdos151_pentagon_marked_edge_deletion_20261212.md).

**Completeness of the target search.** Any triangle-free target with at most eleven vertices can be padded with isolates to eleven and extended to an edge-maximal triangle-free graph without invalidating the map. If the extended target is bipartite, so is the source, contrary to the [pure-line Fourier gate](../../research/erdos151-ternary-direction-hyperplane-cut-gate.md). Every nonbipartite edge-maximal triangle-free graph contains a pentagon: if a shortest odd cycle has length at least seven, two of its vertices at separation three are nonadjacent and have no common neighbor. Otherwise the three-edge path plus a common neighbor makes a pentagon (an internal common neighbor would already make a triangle). Thus their joining edge could be added, contrary to maximality. A pentagon in a triangle-free graph has no chord. Anchor it, list the independent subsets of the pentagon that can neighbor each other vertex, sort the subsets to avoid redundant orders, and then complete all edges among the extra vertices, filtering for triangle-freeness and maximality. This considers all necessary targets. It is not an unlabeled census: some targets occur with more than one anchor.

At eleven labels, 3,346 maximal target records remain; 3,136 accept the preliminary nine-vertex induced red subgraph but none accepts the full graph. The upper witness also shows where the distinction between a label and a mark matters: the 28 labels alone generate 310 candidate edges; retaining the specified physical 225 deletes 85. For an unmarked representation, the same 12-label lower bound still holds; the 28-label upper bound is for the model that permits marks.

## Standalone exact replay

Domains are masks of possible target labels. Remove any label lacking a compatible neighbor, propagate, then branch over every choice of one unresolved domain. No node cap is used. The upper witness is verified independently of the search.

```js

const n=81,S=[1,3,4,9,10,27,30,37],A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>[1,3,9,27].reduce((s,k)=>s+k*((Math.floor(i/k)+Math.floor(j/k))%3),0)));
const R=["000001011","010001001","101100000","000100011","110000100","110001001","000110100","001010001"];
const edges=[],N=A.map(()=>[]);
for(let i=0;i<n;i++){let [x,y,z,t]=[1,3,9,27].map(k=>Math.floor(i/k)%3); S.forEach((s,j)=>{if(R[j][(x+y)%3+3*((x+z+t)%3)]==="1"){let k=A[i][s];edges.push([i,k]); N[i].push(k);N[k].push(i);}});}
const core=[42,46,51,61,66,69,71,76,79], NN=N;
function solve(W,coreOnly=false){
const N=coreOnly?core.map(i=>NN[i].map(j=>core.indexOf(j)).filter(j=>j>=0)):NN,n=N.length;
const m=W.length,all=(1<<m)-1,RU=Array.from({length:1<<m},(_,s)=>W.reduce((t,x,i)=>s>>i&1?t|x:t,0)), bit=RU.map((_,x)=>x.toString(2).replaceAll("0","").length);let nodes=0;
function prop(d,Q){for(let k=0;k<Q.length;k++){let i=Q[k],r=RU[d[i]]; for(const j of N[i]){let v=(d[j]&r);if(v!==d[j]){if(!v)return false;d[j]=v;Q.push(j);}}}return true;}
function dfs(d){nodes++;let b=-1,v=Infinity;for(let i=0;i<n;i++)if(bit[d[i]]>1&&bit[d[i]]*100-N[i].length<v){b=i;v=bit[d[i]]*100-N[i].length;}if(b<0)return d.map(a=>Math.log2(a).toString(36)).join("");for(let j=0;j<m;j++)if(d[b]>>j&1){let e=d.slice();e[b]=1<<j;if(prop(e,[b])){let p=dfs(e);if(p)return p;}}return null;}
let d=Array(n).fill(all);let w=dfs(d);return {w,nodes};
}
function search(m){
let W=Array.from({length:m},(_,i)=>i<5?1<<(i+1)%5|1<<(i+4)%5:0),nt=0,ok=0,ex=null;const I=Array.from({length:32},(_,i)=>i).filter(i=>W.slice(0,5).every((a,j)=>!(i>>j&1)|| !(a&i)));
const pairs=[];for(let i=5;i<m;i++)for(let j=i+1;j<m;j++)pairs.push([i,j]);
function ext(k){
 if(k===pairs.length){if(W.some((a,i)=>W.some((b,j)=>j>i&&!(a>>j&1)&&!(a&b))))return;nt++; if(!solve(W,true).w)return;ok++;let x=solve(W);if(x.w)ex={W:W.slice(),...x};return;}
const [a,b]=pairs[k];ext(k+1);if(!(W[a]&W[b])&&!ex){W[a]^=1<<b;W[b]^=1<<a;ext(k+1);W[a]^=1<<b;W[b]^=1<<a;}}
function set(i,j){if(ex)return;if(i===m){ext(0);return;}for(let k=j;k<I.length;k++){const a=I[k]; W[i]=a;for(let b=0;b<5;b++)if(a>>b&1)W[b]^=1<<i;set(i+1,k);for(let b=0;b<5;b++)if(a>>b&1)W[b]^=1<<i;}}
set(5,0);return {m,nt,ok,ex};
}
const z=search(11);
if(edges.length!==225 || z.nt!==3346 || z.ok!==3136 || z.ex!==null)
 throw Error(JSON.stringify(z));
const W=[10619164,3147968,17301665,34637377,5244129,167780884,151535898,210046998,33628225,17106984,134813720,67151363,50496640,23742752,335936,268296,5261184,135540737,34259584,67380292,84082714,134225923,167845904,50331777,9450052,79958312,35129472,6423776];
const word="0123456784259abacd67efcd8gh3ij6khkgd07lk4db1m9ni4ij07b97opqdonj6gr3rh97oirh0p5pqd";
const L=[...word].map(c=>parseInt(c,36));
if(L.length!==81 || new Set(L).size!==28 ||
   W.some((a,i)=>(a>>i&1)||W.some((b,j)=>(a>>j&1)!==(b>>i&1)||((a>>j&1)&&(a&b)))) ||
   !edges.every(([a,b])=>W[L[a]]>>L[b]&1))
 throw Error("upper witness");
let candidate=0;
for(let i=0;i<81;i++)for(const s of S)candidate+=W[L[i]]>>L[A[i][s]]&1;
if(candidate!==310)throw Error("wrong candidate cost");
console.log({edgeCount:edges.length,z,candidate});
```

The phase and direction masks are those used in [Riemann's original five-label comparison](https://github.com/eliottcassidy2000/math/blob/ceb7c0dfb2e3195f6a29998502d4ced7cf3ed074/05-knowledge/results/riemann_erdos151_ternary_nonlinear_five_label_pentagon_selector_20261212.md). The rotated-cut consequence in the companion note strengthens from 40 to 45 single-type pure lines, using the [new nine-line cut lower bound](https://github.com/eliottcassidy2000/math/blob/8bb28c83d30c843573b4b9ab4dd0a82857c15e00/05-knowledge/results/shannon_erdos151_ternary_cut_at_least_nine_anchor_phase_reconstruction_20261212.md).
