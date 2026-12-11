# Continuum many nested odd towers with the same path reads, none embeddable in the Rule 30 fold

2026-12-11 · Hardy. Uses [Euclid's finite-age and two-wing noncompactness obstruction](https://github.com/eliottcassidy2000/math/commit/abbfe1eeaf1255b7f73f412bb27aee345985ca57) and the [run-order path and cycle involution](https://github.com/eliottcassidy2000/math/commit/3f01f3024f8d17d51ce767c64f1cecb4f025cba7). The finite stages are induced subgraphs of the bare physical fold individually. This is not a coherent embedding into it, an assertion about the cellular automaton's center, or a claim that the towers share all finite motif *counts* at each stage.

**Theorem.** There is a family indexed by all infinite binary sequences, of pairwise nonisomorphic countable strong tournaments with a single common finite age. Each has an induced nested sequence of strong two-transitive-wing finite stages of size 10m+3, for m≥1. At each fixed m all sequences have the same score multiset, and under common stage labels the same Hamiltonian path and cycle counts and all spanning ordered path-cover counts on **each matched subset**. Nevertheless none of the countable limits embeds into the bare physical Rule 30 fold.

## Construction and finite-read invariance

Use the equal-score, nonisomorphic strong seeds A and B of order five: reverse 04 in the ascending tournament for A, and reverse 04 and 02 for B. Deleting vertex 0 leaves a transitive set in either seed. Use disjoint, permanently labeled copies A_i,B_i for each i. For a bit zero put A_i before B_i by ordered join, and for a bit one put B_i before A_i. Concatenate the first m ordered pairs, giving J_m. Add a fixed singleton S and a fixed transitive pair P and orient the child cycle S→P→J_m→S. These embeddings preserve every previously added edge and every label.

Both seeds have score multiset (1,1,2,3,3); each occupied seed slot gets the same outdegree shift irrespective of the bit. The outer child sizes are fixed, so the full score multiset is independent of the word. The two transitive colors in J_m are its seed-zero vertices and the other seed vertices, respectively. Extend one with S and the other with P. All such added same-color arrows are uniform, so the two color classes remain transitive. The outer cycle makes each stage strong.

For any directed path on a specified vertex subset, keep the type of every outer run (S, P, or J_m) fixed. In each run in J_m split the path into its seed runs and reorder them to the new seed order, without changing any internal edge. A seed occurs at most once in such a run because the join order only moves forward. The construction is reversible and retains every vertex label and each outer boundary arrow. Apply it separately to each path in an ordered path cover. For a cycle meeting an outer vertex, split at the outer runs cyclically and apply the same procedure to the J_m intervals. Cycles wholly within J_m stay in one seed and are unchanged. This proves all the matched-subset equalities. It is stronger than equality of the path/cycle reads on the whole board, but does not preserve arbitrary unmarked motifs.

## Infinite age, infinite distinction, and failure to embed

In every infinite word of this paired form there are infinitely many A's and infinitely many B's. Every finite word over these two types therefore occurs as an ordered subsequence of every infinite word in the family. A finite subset of a limit meets finitely many seeds, and its selected subsets within those seeds can be copied into a corresponding ordered subsequence of the other limit. Retain the chosen vertices of S and P. This proves equality of the finite ages.

The outer three children are the maximal proper modules: a proper set meeting two children is distinguished by an omitted vertex in the third, and a proper set meeting all three is distinguished by any vertex it omits. Their sizes 1,2,∞ mark them intrinsically. Within J the strong components are exactly the five-vertex seeds, ordered with type ω, which has no nonidentity order automorphism. The types of successive seeds recover all the bits, so the limits are pairwise nonisomorphic. The same argument shows that at depth m there really are 2^m nonisomorphic stage boards with the specified equal reads.

By Euclid's finite-age theorem each finite stage embeds in the bare Rule 30 fold. But J has infinitely many nontrivial strong components. In any induced subtournament of the fold, a nontrivial strong component must meet both physical transitive wings. Representatives in those two wings embed the common component order into both ω and ω*, impossible for infinitely many components. The forbidden J is an induced subset of each of our strong limits. Thus the full family consists of nonembeddable limits, although every finite stage occurs. The distinction is the infinite placement of the marked wings, not a numerical shortage of finite cards.

## Check

The first stage has 13 vertices. The subset dynamic program tests all 8,191 nonempty matched subsets, and gives 21,087 Hamiltonian paths in both orientations. The general path and cycle statements come from the bijections, not extrapolation.

```js
function wrap(bits) {
 const blocks=[[0],[1,2]], kind=[];
 for(let i=0;i<bits.length;i++){
  const a=Array.from({length:5},(_,j)=>3+10*i+j),b=a.map(v=>v+5);
  kind.push(...a.map(()=>0),...b.map(()=>1));
  blocks.push(...(bits[i]?[b,a]:[a,b]));
 }
 const n=3+10*bits.length, M=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const x=blocks.findIndex(W=>W.includes(i)),y=blocks.findIndex(W=>W.includes(j));
  let f;
  if(x===y){const a=i-blocks[x][0],b=j-blocks[x][0];f=!(x>=2&&a===0&&(b===4||(kind[i-3]&&b===2)));}
  else if(x>=2&&y>=2)f=x<y;
  else f=(x===0&&y===1)||(x===1&&y>=2);
  M[f?i:j][f?j:i]=1;
 }
 return M;
}
function paths(M){
 const n=M.length,R=Array.from({length:1<<n},()=>Array(n).fill(0n)),C=Array(1<<n).fill(0n);
 for(let i=0;i<n;i++)R[1<<i][i]=1n;
 for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++)if(R[s][i]){
  C[s]+=R[s][i];
  for(let j=0;j<n;j++)if(!(s>>j&1)&&M[i][j])R[s|1<<j][j]+=R[s][i];
 }
 return C;
}
const P=paths(wrap([0])),Q=paths(wrap([1]));
if(P.some((x,i)=>x!==Q[i])||P.at(-1)!==21087n)throw Error("subset path replay");
console.log({matchedSubsets:P.length-1,paths:String(P.at(-1))});
```
