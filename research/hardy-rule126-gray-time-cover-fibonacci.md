# A Fibonacci minimum cover for the Rule 126 Gray panel

[Weil's pair-conflict criterion](https://github.com/eliottcassidy2000/math/blob/5b641b2583aef89d4a897f553a3b9fba3f1f4f26/research/weil-rule126-arbitrary-time-sets-pair-obstruction.md) implies a sharp covering answer: in one aligned panel with k low offset bits and fixed live coarse offset, the least number of columns whose union covers all 2^k offsets is **F_(k+1)**, with F_1=F_2=1. There are just as many named offsets that are pairwise impossible in one column.

## Proof

On k-bit words let G_k have an edge whenever the pair conflict mask r & s & ((r>>1) XOR (s>>1)) is nonzero. The fixed upper bit cancels. An independent set of G_k is exactly a set that one column covers, so coloring G_k is equivalent to covering the time panel.

Map each word with low bit zero to the word obtained by setting that bit to one. This operation does not delete any neighbor already present for a low-zero word: no conflict with it used bit zero, and all higher bits are unchanged. The map extended by identity on odd words is a graph homomorphism onto the subgraph of odd words (no conflicting pair collapses). Thus the cover number is unchanged by restricting to odd words, and any clique there is one in the full graph.

Among odd words, divide according to bit one. The two groups are completely joined since every pair across the groups conflicts at bit zero. In the group ending 01, the two low bits can be dropped, giving G_(k−2). In the group ending 11, the low bit can be dropped, giving exactly the odd-word subgraph of G_(k−1). The chromatic and clique numbers therefore satisfy the same Fibonacci recursion, with one at widths 0 and 1. If an explicit column is desired for a color class, assign each constrained Gray bit the common required value from the pair-conflict criterion and fill unassigned bits arbitrarily.

At k=10, **89** columns are necessary and sufficient to cover the 1,024 time offsets. This is the transversal problem, not the distinct maximum-size-of-one-column problem or the size of a largest dyadic time cube. It concerns the fixed public Rule 126 pattern and asserts nothing about the Rule 30 prize.

## Exact replay

Checked every pair of offsets through k=10 (698,027 pairs), together with the explicit clique and the coloring using exactly one palette per clique vertex.

```js
console.log((() => {
const F=[1,1], C=[[0],[1]];
function color(k,r){if(k<=1)return 0;return (r&2)?F[k-2]+color(k-1,r>>1):color(k-2,r>>2)}
let pairChecks=0;
const conf=(r,s)=>Boolean(r&s&((r>>1)^(s>>1)));
for(let k=0;k<=10;k++){
 if(k>=2){F[k]=F[k-1]+F[k-2];C[k]=[...C[k-2].map(r=>4*r+1),...C[k-1].map(r=>2*r+1)]}
 const N=1<<k;
 for(let r=0;r<N;r++)for(let s=0;s<r;s++){if(color(k,r)===color(k,s)&&conf(r,s))throw Error('color');pairChecks++}
 for(let i=0;i<C[k].length;i++)for(let j=0;j<i;j++)if(!conf(C[k][i],C[k][j]))throw Error('clique');
 if(new Set(C[k].map(r=>color(k,r))).size!==F[k])throw Error('cover');
}
return {F,pairChecks};
})());
```
