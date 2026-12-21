# Two-anchor wheel cutoff 3001 by bidirectional nondeterministic residual languages

Extend [Euler's deterministic layered-language proof](https://github.com/eliottcassidy2000/math/blob/788c8cf1271b75f1134dad471560f2eb21e7f560/research/gilbreath-two-anchor-wheel-3109-layered-language.md) and the [exact seam state proof](https://github.com/eliottcassidy2000/math/blob/e49a1084f41e5e998ee520c3395eb2efc74886a6/research/gilbreath-wheel-dynamic-state-coalescence-3203.md). This uses the same two outer indexed prime anchors 3 and 16,290,089 and the complete indexed mod-4 ending word, but lowers the candidate wheel to **3001**. No internal anchor, cap, raw magnitude, higher row bit, or individual composite blocker is supplied. The sieve itself still uses all odd prime factors through3001 on this finite range.

## 1. Nondeterministic fold without subset explosion

A finite fixed-length word language is represented by a layered directed edge-labeled graph, with single start and terminal classes and every edge on a successful path. There is no requirement that outgoing labels at a vertex be distinct. The language is the set of label strings on paths.

Given the old language graph, apply the one-step absolute-difference transducer directly as an NFA. Its hidden state is a pair (a,q), the previous input label and the old continuation vertex reached. For the first output, follow two original edges (a then b) and emit |a-b| at state (b,r), where r is the vertex after the second input. Each later step follows an edge q --b--> r, emits |a-b|, and moves to (b,r). Identical pairs may be merged. Multiple outgoing edges with the same emitted label are retained if they reach different states. This exact construction expresses the entire image language without determinizing sets of pairs. Every accepted output has a complete original input path, and every input path yields its fold word.

Now merge vertices in any layer with the same *structural suffix signature*: the same set of pairs (outgoing label, equivalence class of successor). Compute classes bottom-up, starting with all terminal states equal. Equal signatures imply equal residual suffix languages by induction. Merging such states preserves the complete accepted language. Apply the dual operation by reversing the graph, doing the same bottom-up quotient, then reversing back; this merges states with identical structurally witnessed prefix languages. Prefix merging is sound as well: every prefix reaching one identified state is a prefix reaching the other, so its outgoing union introduces no new full word. Repeat suffix and prefix passes if helpful. Neither operation is claimed to minimize the NFA globally; each is an exact quotient of the accepted language.

The resulting pipeline is the curried one-letter seam plus bidirectional residual-lift equivalence. It retains which continuation belongs to which previous label; no marginal union of possible heights is used. A graph has singleton language once every edge at each layer carries that layer's same label, since all its edges remain on complete paths.

## 2. Exact finite replay

The indexed actual ending word comes from the first 1,048,576 half-gaps starting at prime3. With candidate wheel through3001, the earliest/latest arithmetic rank paths leave **25,770 ambiguous prime labels** in 10,412 blocks. The earliest completion has a binary row at depth168 (no full prime reconstruction needed). The first possible ambiguous label is rank608069, far beyond the initial wall verification through168.

Check overlapping input windows of 512 intended output sites plus 256 right collar, expanding ends to forced ranks. In each window construct the arithmetic path language, fold as NFA, and apply one suffix/prefix/suffix reduction per fold. All 861 windows collapse by depth **168**. Peak minimized width is2359 (the old deterministic guard2000 would be too small), largest minimized graph42,420 vertices and49,402 edges. The worst-width window is raw rank interval [967749,968517], which coalesces by143. There are no unresolved windows. At the final depth168, the window cover begins before the first affected output and runs through the last valid output; the final window includes the right endpoint. All earlier unaffected entries coincide automatically.

The earliest reference is independently folded to binary row168, and the first168 leading entries (which all completions share) are1. Thus every permitted candidate tape shares the binary row168 and the initial wall. Subsequent normalized rows remain binary and the preceding raw wall value1 remains1. This proves the entire finite prefix in the relaxed wheel model. The cutoff is still substantial; the result is not a uniform theorem on prime gaps and does not infer the indexed ending word from two primes alone.

As an independent comparison, for Euler's P3109 hot window [1027731,1028154], suffix-only NFA coalesces by64 with maximum width182; adding the prefix quotient reduces peak width to106 and total vertices1536, compared with Euler's deterministic peak width119. Running additional quotient passes to a fixed point does not change that particular peak. This explains why the 2.225-million Cartesian product need not appear in the language graph at all.

## 3. Replay implementation

The code builds all admissible candidate paths between forced ranks. The predicate that all path labels have coalesced does not require the graph to be deterministic. All arithmetic and labels are exact integers.

```js

function setup(P,a){let N=a.length,pr=new Int32Array(N+1);pr[0]=3;for(let i=0;i<N;i++)pr[i+1]=pr[i]+2*a[i];let M=pr[N],s=new Uint16Array(M+1);for(let q=3;q*q<=M;q+=2)if(!s[q])for(let j=q*q;j<=M;j+=2*q)if(!s[j])s[j]=q;let C=[];for(let j=3;j<=M;j+=2)if(!s[j]||s[j]>P)C.push(j);let E=new Int32Array(N+1),L=new Int32Array(N+1);E[0]=0;L[N]=C.length-1;for(let i=1;i<N;i++){let j=E[i-1]+1;while((C[j]^pr[i])&2)j++;E[i]=j}E[N]=C.length-1;for(let i=N-1;i>0;i--){let j=L[i+1]-1;while((C[j]^pr[i])&2)j--;L[i]=j}L[0]=0;let first=0;while(first<N&&E[first]===L[first])first++;return {N,pr,C,E,L,first}}
function make(z,start,end,rev=false){
 let {C,E,L,pr}=z,G=[[[]]],ids=new Map([[E[rev?end:start],0]]);
 for(let k=0;k<end-start;k++){let i=rev?end-k-1:start+k+1,lev=G.at(-1),next=[],to=new Map();for(let [j,id] of ids){let l=rev?E[i]:Math.max(j+1,E[i]),h=rev?Math.min(j-1,L[i]):L[i];for(let y=l;y<=h;y++)if(!((C[y]^pr[i])&2)){if(!to.has(y)){to.set(y,next.length);next.push([])}lev[id].push([Math.abs(C[y]-C[j])/2,to.get(y)])}}ids=to;G.push(next)}return G
}
function suffix(G){let n=G.length,ids=G[n-1].map(()=>0),out=Array(n);out[n-1]=[[]];for(let i=n-2;i>=0;i--){let at=new Map(),rows=[],newIds=[];for(let row of G[i]){let z=row.map(([v,j])=>[v,ids[j]]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);let uniq=[],key="";for(let [v,j] of z){let p=v+","+j;if(uniq.length&&p===key.slice(key.lastIndexOf(";")+1))continue;uniq.push([v,j]);key+=(key?";":"")+p}let k=at.get(key);if(k===undefined){k=rows.length;at.set(key,k);rows.push(uniq)}newIds.push(k)}out[i]=rows;ids=newIds}return out}
function reverse(G){let out=G.map(a=>a.map(()=>[])).reverse(),n=G.length;for(let i=0;i<n-1;i++)for(let j=0;j<G[i].length;j++)for(let [v,k] of G[i][j])out[n-2-i][k].push([v,j]);return out}
function count(G){let nodes=0,width=0,edges=0;for(let a of G){nodes+=a.length;width=Math.max(width,a.length);for(let r of a)edges+=r.length}return {nodes,width,edges}}
function reduce(G,mode){G=suffix(G);if(mode===0)return G;while(true){let n=count(G).nodes;G=reverse(suffix(reverse(G)));G=suffix(G);if(count(G).nodes===n)return G;if(mode===1)return G}}
function foldNFA(G,lim){let H=[[[]]],states=[],at=new Map();
 function intern(b,j,at,states,rows){let key=b+","+j,id=at.get(key);if(id===undefined){id=states.length;at.set(key,id);states.push([b,j]);rows.push([])}return id}
 let lev=H[0][0],root=G[0][0],newrows=[];for(let [a,i] of root)for(let [b,j] of G[1][i])lev.push([Math.abs(a-b),intern(b,j,at,states,newrows)]);H.push(newrows);
 for(let k=2;k<G.length-1;k++){let rows=H.at(-1),next=[],to=new Map(),nr=[];for(let i=0;i<states.length;i++){let [a,j]=states[i];for(let [b,r] of G[k][j])rows[i].push([Math.abs(a-b),intern(b,r,to,next,nr)])}if(next.length>lim)return null;states=next;H.push(nr)}
 return H
}
function singleton(G){for(let i=0;i<G.length-1;i++){let label=-1;for(let row of G[i])for(let [v,j] of row){if(label<0)label=v;else if(label!==v)return false}}return true}
function run(z,start,end,T,lim=20000,mode=1,rev=false){let G=reduce(make(z,start,end,rev),mode),peak={nodes:0,width:0,edges:0},hist=[];for(let t=0;t<=T;t++){let q=count(G);for(let k in peak)peak[k]=Math.max(peak[k],q[k]);if(t%25===0)hist.push([t,q.width,q.nodes]);if(singleton(G))return {t,...peak,hist};if(t===T)break;G=foldNFA(G,lim);if(!G)return {t:-1,stopped:t,...peak,hist};G=reduce(G,mode)}return {t:-1,...peak,hist}}


const z=setup(3001, /* actual first 1,048,576 half-gaps, supplied index/parity required */ halfGaps);
const T=256,W=512;let maxT=0,done=0;
for(let j=Math.max(0,z.first-T);j<z.N-T;j+=W){
 let l=j,h=Math.min(z.N,j+W+T);
 while(l>0&&z.E[l]!==z.L[l])l--;
 while(h<z.N&&z.E[h]!==z.L[h])h++;
 let ans=run(z,l,h,T,20000,1,false);
 if(ans.t<0)ans=run(z,l,h,T,20000,1,true);
 if(ans.t<0)throw Error(JSON.stringify({l,h,ans}));
 maxT=Math.max(maxT,ans.t);done++;
}
console.log({done,maxT});
```
The variable halfGaps may be produced by exact sieve for the finite fixture, but the arithmetic graph uses only its indexed parity word and outer endpoint. For the independent binary-reference test, build half-gaps directly from the earliest candidate chain E and fold its first 168 rows; the observed reset is168. It is enough to check initial 168 raw leading differences because the earliest ambiguity starts later. In particular no actual prime magnitudes at the ambiguous labels enter the graph verification.

The structural next target is a uniform bound on residual language extinction for arithmetic wheel completions. The bidirectional quotient provides a concrete finite observer in the same spirit as the two-boundary integral gluing: equal continuations must be identified before multiplication, and no global height theorem follows solely from doing so.
