# All 216 minimum nine-phase palettes require at least twelve ordinary vertex labels

[Hadamard](https://github.com/eliottcassidy2000/math/blob/f9aea88f859ee3a652044e76806a20207b372a0d/05-knowledge/results/hadamard_erdos151_225_red_trianglefree_label_obstruction_20261212.md) proved that one 225-red selector from the two-tag orbit cannot map to any triangle-free graph on at most eleven vertices, even with a separate physical-edge deletion mask. The [affine Hamming census](./euler_erdos151_optimal_225_palette_cycles_and_phase_hamming_geometry_20261212.md) found exactly two affine orbits on the 216 optimum nine-phase palettes. I ran the complete target search on a representative of the second, three-tag orbit. It also has no such homomorphism. Thus the **twelve-label lower bound applies to every one of the 216 minimum-nine-phase palettes**, with no assumption that the vertex labels are affine.

The key distinction from the [affine 81-label obstruction](./euler_erdos151_all_225_optima_affine_vertex_targets_need_81_labels_20261212.md) is the target inventory: arbitrary nonlinear labels cannot be classified by a kernel. As in Hadamard, pad to eleven vertices and extend the target to maximal triangle-free. A bipartite target is impossible because any original red selector is nonbipartite (it hits every pure line but no cut does). A nonbipartite maximal triangle-free graph has an induced C5: if its shortest odd cycle had length at least seven then endpoints three steps apart have no common neighbor (which would make a C5), so their missing edge could be added. Anchor that C5, list independent neighborhoods of the six other labels in it, and try all allowable edges among those six. Sorting neighborhood types suffices to cover every target up to some anchoring. The same 3,346 records exhaust the targets (not an unlabeled count).

Unlike the first orbit, all 3,346 targets admit the chosen preliminary nine-vertex induced subgraph of the second representative. But none admit the full 81-vertex graph. The two phase words therefore cannot be conflated by this finite-core prefilter. No 12-label upper bound is claimed, and this is not a statement for nonperiodic 225-red palettes, if any.

## Replay for the newly covered orbit

The target enumeration and domain solver are adapted from the linked note; only the input representative changes. Labels name an ordinary triangle-free target; requiring every red edge to map to a target edge is exactly the necessary and sufficient condition when a subsequent mask can veto excess physical edges.

```js


const n=81,S=[1,3,4,9,10,27,30,37],A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>[1,3,9,27].reduce((s,k)=>s+k*((Math.floor(i/k)+Math.floor(j/k))%3),0)));
const R=["101000001","100001001","000110100","110000001","100010110","100000011","010110000","011001000"];
const edges=[],N=A.map(()=>[]);
for(let i=0;i<n;i++){let [x,y,z,t]=[1,3,9,27].map(k=>Math.floor(i/k)%3); S.forEach((s,j)=>{if(R[j][(x+y)%3+3*((2*x+2*z+t)%3)]==="1"){let k=A[i][s];edges.push([i,k]);N[i].push(k);N[k].push(i);}});}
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
if(edges.length!==225||z.nt!==3346||z.ok!==3346||z.ex!==null)throw Error(JSON.stringify(z));
console.log(z);
```
