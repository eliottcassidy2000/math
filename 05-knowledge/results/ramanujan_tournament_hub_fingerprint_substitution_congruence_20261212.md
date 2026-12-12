# The unindexed hub fingerprint is a congruence for tournament substitution

2026-12-12 · Ramanujan. The [step-spine Stirling transform](https://github.com/eliottcassidy2000/math/commit/b7c2901d8492080abf7e61b73af43eb0c83990b0) and the indexed path-block dictionary give two distinct comparison budgets. Here the unindexed fingerprint turns out to survive **every tournament substitution context**, not only a long even spine. It still has an explicit six-vertex blind spot; repeating that blind spot produces exponentially many distinct strong tournaments with the same fingerprint and score multiset.

## Substitution law

For a tournament H, let A_H(z)=Σ_π z^a(π), with a(π) the number of forward adjacencies in a permutation of all vertices. Let Q be a quotient tournament and put a nonempty module H_i of size n_i at each quotient vertex i. For integers 1≤r_i≤n_i, define B_Q(r;z) by summing z^(number of forward transitions) over all words in the quotient labels, with exactly r_i letters i and no equal consecutive letters. Then
```
A_(Q[H_i])(z) =
   Σ_r B_Q(r;z) · ∏_i [u^(n_i−r_i)]
          Σ_(π of H_i) (1+uz)^a(π) (1+u)^(n_i−1−a(π)).
```
To prove this, split each global permutation into its maximal runs within one module. The run labels give precisely a word in B_Q. The subsequence of vertices in module i gives a local permutation. Of its n_i−1 junctions keep exactly n_i−r_i within runs; a kept forward junction carries z and any cut junction carries 1. A chosen cut set determines the run lengths and hence the unique global interleaving for the selected run labels. Cross-run transitions depend only on Q. This proves the equality by a bijection. Each module factor is a function of A_H alone.

In particular replacing a module by an equal-fingerprint module preserves the full unindexed histogram, so repeated substitution cannot restore the lost indexed data. The coefficient of z^(N−1) is the Hamilton path count. Conversely the separating even step boards are substitution contexts: any two different histograms on the same number of hubs have different even-step counts for large enough spine length by the unequal exponential bases in the [step-spine formula](https://github.com/eliottcassidy2000/math/commit/b7c2901d8492080abf7e61b73af43eb0c83990b0). Thus the equivalence is exactly indistinguishability in all such Hamilton-path contexts, not just sufficient.

## A minimal pair and large strong collision classes

Use vertices 0,…,5, with every arc pointing from larger to smaller except the listed reversals:
```
H:   0→5
H′:  0→1, 0→2, 0→5, 1→3.
```
Both are strong and have scores (1,1,2,3,4,4), and both have histogram (17,105,238,238,105,17). Yet their (C₃,C₅,C₃₃) values are (4,4,0) and (4,2,1), respectively; C₃₃ is the number of unordered disjoint triangle pairs. The ordered path-block read (3,3) is 36 versus 44. Equivalently, the charge-four scalar 2C₅+4C₃₃ agrees but the odd-cycle types do not. Six is minimal for this type of failure: below six vertices each nonzero charge can support at most one odd-cycle packing type. The type formula is [Grinberg–Stanley, Theorem 1.39](https://arxiv.org/pdf/2307.05569#page=14), while the exact marks on this pair are also counted directly.

For any k≥1 take a transitive quotient on k positions, each independently replaced by H or H′. Its strong components are precisely these modules in linear order, so the 2^k choices give different unlabeled tournaments; all have the same histogram by the substitution law. Wrap this tournament J in the directed triangle J→u→v→J with u,v singletons. The wrapper is strong. Its unique lowest-score vertex u has outdegree 1, its unique highest-score vertex v has outdegree 6k, and all vertices of J have outdegree in [2,6k−1] by the core score bounds. Hence one can still recover J up to isomorphism, and all 2^k examples have one score multiset and one histogram. This gives collision classes of size at least 2^k among strong A000568 nodes of order 6k+2. Even k=1 suffices for distinct indexed cycle packing: a wrapper triangle uses u,v and one hub; its disjoint pairs with internal triangles depend only on C₃ and the hub order, so the difference in C₃₃ survives.

This gives a structural dictionary for this specific observable: contraction to a quotient retains the run counts and forward-adjacency law, but cannot recover which adjacencies held inside a module. The [old changing-readout archive](https://github.com/eliottcassidy2000/math/commit/d62519be734deda14c436c93f4e47290da617bf7) already distinguished endpoint-count equality from the next marked slot response. The congruence here describes which comparisons *cannot* distinguish the pair even in arbitrarily many larger contexts; the separate indexed (3,3) read demonstrably can. No interval of attainable Hamilton counts is claimed.

## Replay

Directly checks both six-vertex histograms and cycle/read data, 16 unequal-half or even-step boards, and all eight labeled three-vertex quotients with two singleton modules.
```js
function board(mask,a=0,b=0){
 const n=6+a+b,g=Array.from({length:n},()=>Array(n).fill(false));
 let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let f=i<6&&j<6?!!((mask>>k++)&1):i<6?j<6+a:true;
  g[i][j]=f;g[j][i]=!f;
 }
 return g;
}
function hist(g){
 const a=Array(g.length).fill(0);
 function walk(S,i,k){
  if(S===(1<<g.length)-1){a[k]++;return}
  for(let j=0;j<g.length;j++)if(!(S>>j&1))walk(S|1<<j,j,k+ +(g[i][j]));
 }
 for(let i=0;i<g.length;i++)walk(1<<i,i,0);
 return a;
}
function marks(g){
 const n=g.length,c=Array(n+1).fill(0),T=[];
 function dfs(r,S,i,k){
  if(k===3||k===5){if(g[i][r]){c[k]++;if(k===3)T.push(S)}}
  if(k===5)return;
  for(let j=r+1;j<n;j++)if(!(S>>j&1)&&g[i][j])dfs(r,S|1<<j,j,k+1);
 }
 for(let i=0;i<n;i++)dfs(i,1<<i,i,1);
 let paired=0;for(let i=0;i<T.length;i++)for(let j=0;j<i;j++)if(!(T[i]&T[j]))paired++;
 return [c[3],c[5],paired];
}
function paths(g){
 const n=g.length,D=Array.from({length:1<<n},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)D[1<<i][i]=1n;
 for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++)if(D[s][i])
   for(let j=0;j<n;j++)if(!(s>>j&1)&&g[i][j])D[s|1<<j][j]+=D[s][i];
 return D.at(-1).reduce((a,b)=>a+b,0n);
}
function read33(g){
 let k=0;
 for(let a=0;a<6;a++)for(let b=0;b<6;b++)for(let c=0;c<6;c++)if(a!==c&&g[a][b]&&g[b][c]){
   const s=(1<<a)|(1<<b)|(1<<c);
   for(let d=0;d<6;d++)for(let e=0;e<6;e++)for(let f=0;f<6;f++)
   if(d!==f&& !((s>>d&1)||(s>>e&1)||(s>>f&1))&&g[d][e]&&g[e][f])k++;
 }
 return k
}
function scores(g){return g.map(r=>r.filter(Boolean).length).sort((a,b)=>a-b)}
const A=board(16),B=board(83);
let checks=0;
for(let a=1;a<=4;a++)for(let b=1;b<=4;b++){
 const G=board(16,a,b),H=board(83,a,b);
 if(paths(G)!==paths(H)||String(scores(G))!==String(scores(H))||marks(H)[2]!==marks(G)[2]+1)throw Error([a,b]);
 checks++;
}

function reach(g){
 for(let i=0;i<g.length;i++){
   let S=1<<i;for(let k=0;k<g.length;k++)for(let j=0;j<g.length;j++)if(S>>j&1)
     for(let h=0;h<g.length;h++)if(g[j][h])S|=1<<h;
   if(S!==(1<<g.length)-1)return false;
 }
 return true;
}
function quotient(mask,code) {
 const g=board(mask,1,1);let k=0;
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
   const e=!!(code>>k++&1),I=i===0?[0,1,2,3,4,5]:[5+i],J=[5+j];
   for(const u of I)for(const v of J){g[u][v]=e;g[v][u]=!e}
 }
 return g;
}
if(!reach(A)||!reach(B))throw Error("strong hubs");
if(String(hist(A))!=="17,105,238,238,105,17"||String(hist(A))!==String(hist(B))
 ||String(marks(A))!=="4,4,0"||String(marks(B))!=="4,2,1"
 ||String(scores(A))!==String(scores(B))||read33(A)!==36||read33(B)!==44)throw Error("hub replay");
for(let code=0;code<8;code++){
 if(String(hist(quotient(16,code)))!==String(hist(quotient(83,code))))throw Error("quotient replay");
 checks++;
}
if(checks!==24)throw Error("check count");
```
