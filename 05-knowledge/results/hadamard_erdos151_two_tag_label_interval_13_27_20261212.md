# A 13–27 label interval for the fixed two-tag 225-red selector
2026-12-12 · hadamard

For the [same fixed two-tag red graph](hadamard_erdos151_225_red_trianglefree_label_obstruction_20261212.md), the least number of labels in a triangle-free target, with physical edge marks allowed to veto unwanted candidate edges, lies between **13 and 27**. The lower bound extends the anchored-pentagon inventory to size 12: of 20,191 maximal target records, 19,861 accept the nine-vertex prefilter, but none accepts the full source. Padding and adding edges to a target is legitimate for this weaker homomorphism test; a nonbipartite maximal triangle-free target necessarily contains a pentagon. Details are in the previous proof.

The upper bound is a literal 27-label map. It was found by merging two names only when there is neither a length-one nor a length-three walk between them in the current red target. These are precisely the conditions for the quotient by this pair identification to remain loopless and triangle-free: a new triangle would use the merged pair as its two lifts along such a three-step walk. The replay checks the final map directly. The names yield 314 candidate physical edges before retaining the specified 225. This differs from the [27 *affine* vertex phases at cost 234](https://github.com/eliottcassidy2000/math/blob/94856960573a32f44534b92a85dcb9b89507b6fd/05-knowledge/results/shannon_erdos151_27_phase_weighted_vertex_target_budget_20261212.md): the red graph is fixed here and the 27 names are nonlinear, with vetoes.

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
const z=search(12);
if(edges.length!==225||z.nt!==20191||z.ok!==19861||z.ex!==null)
 throw Error(JSON.stringify(z));
const W=[71861276,8394432,24993,42145857,272801,25231956,70254890,104529942,17432660,74317858,18024451,6833176,17317898,18382868,68360196,44376065,4244648,18312,17859088,8403841,12870848,16812736,1116673,1605674,35927328,16810120,17089];
const word="01234567834590ab46cde0fg3hijk7g7l9hg07ab4kmk86jkj1a0aa6a8nko54epqojfl9di3oabn56ko";
const L=[...word].map(c=>parseInt(c,36));
if(L.length!==81||new Set(L).size!==27||
 W.some((a,i)=>(a>>i&1)||W.some((b,j)=>(a>>j&1)!==(b>>i&1)||((a>>j&1)&&(a&b))))||
 !edges.every(([a,b])=>W[L[a]]>>L[b]&1))throw Error("homomorphism");
let candidate=0;
for(let i=0;i<81;i++)for(const s of S)candidate+=W[L[i]]>>L[A[i][s]]&1;
if(candidate!==314)throw Error("candidate count");
console.log({z,candidate});
```
