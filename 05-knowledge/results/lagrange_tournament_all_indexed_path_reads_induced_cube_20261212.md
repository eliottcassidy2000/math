# An induced metagraph cube invisible to every indexed path-block read

[Ramanujan's six-vertex pair](https://github.com/eliottcassidy2000/math/commit/e81ab2f681aa4b080a673523c0469a77e64c546c) hides a change from the unindexed histogram but not the indexed reads. There is a smaller, five-vertex pair related by one arc flip that hides the change even from *all* indexed path-block reads. On 5k+2 vertices it gives an **induced k-cube** of strong tournament classes, all with one score multiset and the same complete indexed path-block data. A four-vertex subtournament deck nevertheless sees each edge of that cube.

## The full indexed law under substitution

For a permutation of the vertices keep the entire binary adjacency mask: bit j records whether vertex j points to vertex j+1. Its distribution is equivalent by inclusion-exclusion to the counts with every bit in any prescribed set forced to be forward. Those forced-bit sets are precisely the indexed ordered path-block readings (cut the permutation wherever a bit is not prescribed). The [Grinberg–Stanley cycle expansion](https://arxiv.org/abs/2307.05569) is one way to compute these data, but the following congruence uses only the masks.

In a quotient tournament with substituted modules, fix a global sequence of module labels of the correct multiplicities. Each permutation with that label sequence is specified uniquely by its local permutation in each module. At a prescribed adjacency crossing two modules the quotient decides the result. At a prescribed adjacency within one module, the two entries are neighboring entries in its local subsequence, at positions determined by the global label sequence. Thus every condition on a full global adjacency mask reduces to conditions on specified local bits and to fixed quotient bits. Summing over label sequences proves that equality of the **full indexed mask law** survives every tournament substitution, without forgetting the bit positions.

## Seed pair and induced cube

Use vertices 0,...,4 with default arcs from larger to smaller. In A reverse 0–4; in B reverse 0–4 and 0–2. Both are strong, have scores (1,1,2,3,3), and have the same full table of 16 mask counts in ordinary low-bit-first integer encoding:

    9,8,7,8,7,6,7,8,8,7,6,7,8,7,8,9.

They are not isomorphic: the unique score-two vertex beats two score-one vertices in A, but one score-one and one score-three vertex in B.

Put either A or B at each of k successive positions of a transitive tournament S, and add u,v with S→u→v→S. The wrapped class is strong; u is uniquely of score 1 and v uniquely of score 5k. Removing them recovers the core, whose strong components are its modules, in transitive order. Thus all 2^k choices are distinct. Their equality of indexed readings follows from the congruence; their scores agree because the score offsets depend only on the slot.

One arc flip per changed slot gives every cube edge. Conversely a one-flip step preserving the whole sorted score multiset must change two consecutive scores by swapping them: one score decrements, the other increments. Distinct core slots have score intervals [2+5j,4+5j], separated by gaps, so no two adjacent scores can lie in different core slots. A flip involving u could only swap its score with a score-two core vertex; the new score-one vertex would then lose to v, whereas in every target u beats v. Likewise a swap involving v would make the new highest vertex beat u, violating the target u→v arc. An edge between u and v cannot preserve scores either. Thus any edge between two family members changes only one core slot. The unchanged blocks have the same positions in the ordered component decomposition of any target, since their score intervals are disjoint. This proves induced, not merely spanning, cube adjacency.

For the four-vertex deck, A has three strong and two transitive copies, whereas B has two strong, one transitive, one source-over-cycle and one sink-under-cycle. Four-sets using fewer than four vertices of the changed module see only its decks through order three, which agree (both have three cyclic triples). Hence any cube edge changes the four-vertex deck by exactly the seed deck difference. Among cube members this extra read measures Hamming weight, not the positions of the changes.

## Exact seed replay

```js
function board(n,mask){
 let k=0;const g=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)
  if(mask>>k&1)g[i]|=1<<j;else g[j]|=1<<i;
 return g;
}
function pc(x){let n=0;while(x){x&=x-1;n++;}return n;}
function strong(g){
 const n=g.length;
 for(let i=0;i<n;i++){
  let S=1<<i;
  for(let p=0;p<n;p++)for(let j=0;j<n;j++)if(S>>j&1)S|=g[j];
  if(S!==(1<<n)-1)return false;
 }
 return true;
}
function cycles(g){
 const n=g.length,C=Array.from({length:n+1},()=>[]);
 for(let r=0;r<n;r++){ (function dfs(m,u,k){
  if(k>=3&&k%2&&(g[u]>>r&1))C[k].push(m);
  for(let v=r+1;v<n;v++)if(!(m>>v&1)&&(g[u]>>v&1))dfs(m|1<<v,v,k+1);
 })(1<<r,r,1); }
 return C;
}
function signature(g){
 const C=cycles(g);let d=0;
 for(let i=0;i<C[3].length;i++)for(let j=0;j<i;j++)if(!(C[3][i]&C[3][j]))d++;
 return [g.map(pc).sort((a,b)=>a-b).join(''),C[3].length,C[5]?.length||0,d].join(':');
}
function iso(g,h){
 const n=g.length,p=[],a=g.map(pc),b=h.map(pc);
 function dfs(i,m){
  if(i===n)return true;
  for(let v=0;v<n;v++)if(!(m>>v&1)&&a[i]===b[v]&&p.every((u,j)=>(g[i]>>j&1)===(h[v]>>u&1))){
   p.push(v);if(dfs(i+1,m|1<<v))return true;p.pop();
  }
  return false;
 }
 return dfs(0,0);
}

const A=board(5,8),B=board(5,10);if(iso(A,B)||!strong(A)||!strong(B)||signature(A)!==signature(B))throw Error("pair");
function masks(g) {
 const n=g.length,out=Array(1<<(n-1)).fill(0);
 function walk(p,S,m){
  if(p.length===n){out[m]++;return;}
  for(let i=0;i<n;i++)if(!(S>>i&1)){
   const b=p.length?(g[p.at(-1)]>>i&1)<<(p.length-1):0;
   walk([...p,i],S|1<<i,m|b);
  }
 }
 walk([],0,0);return out;
}
const v=masks(A);if(String(v)!==String(masks(B)))throw Error("indexed");
console.log(signature(A),v.join(","));

```
