# The left-edge sum is a complete one-predecessor transfer mark on the capped collision fibers

Extend [Kaczynski's same-predecessor counterexample](https://github.com/eliottcassidy2000/math/blob/78faee0589e7900dc1eb0452d3b53a432535c10c/research/gilbreath_cap14_suffix_hazard_predecessor_transport_20261214.md) by asking which *new right-edge value* one can recover, rather than only which hazard flag changes. For each capped relative shape, remove the trial successor gap before computing the old left edge L. The transfer is the integer-valued response (b_L(y)) to a virtual half-gap (y>0), with the old right edge held fixed. Virtual queries here need not be admissible extensions.

Let (s_L=\sum L). For every pair within one of the deepest Rule 90 block fibers at 56, 57, or 58 labels, the following are equivalent in the cap-14 mode-2 shape bank:
1. Their left-edge sums agree.
2. Their entire positive-integer predecessor transfer functions agree.

There are respectively 65, 24, and 20 collision pairs. The sums distinguish 43, 17, and 19 of them. One virtual evaluation at y=84, 77, or 86, respectively, distinguishes exactly the same pairs, and these are the first positive queries with that property. At 58 labels the only unresolved pair is rows 36 and 47 of the pinned enumerator, indexing from zero. This is not a rule that every integer fold function is determined by its sum: L=(2,1), L'=(3), y=1 give the same sum and outputs 0 and 2.

Even a perfect transfer mark does not replace the committed hazard register. Among transfer-equivalent pairs, respectively 17, 3, and 0 already differ on the old successor flag or earlier trial set. So equality of every single virtual (b_L(y)) does not imply equality of the stopped state only on the strength of the transfer equality. Also, this result neither merges live and committed registers nor asserts equality for two successive actual prepends.

## Exact certificate
For y≥s_L no reflection occurs, so (b_L(y)=y-s_L). Thus different sums necessarily distinguish and equal sums only require the finite test through the larger sum. Check the capped bank using `shapes()` and `haz()` from the pinned [transfer replay](https://github.com/eliottcassidy2000/math/blob/bc9370e9d8bbbce45c0bf1f1b41886e9712517ab/research/replay_gilbreath_cap14_suffix_transfer_across_predecessor_20261214.js). Keep the source prefix ending just before `const S=shapes()`, then append the code below. The scan also reports the first attaining y and, for contrast, the numbers distinguished by each of the seven small virtual half-gaps. Including y=0 in the table comparison only strengthens the equal-sum direction.

Archive connection: the [pants-boundary ledger](https://github.com/eliottcassidy2000/math/blob/023d44e222c61a262064ec27b6b64b71416b9fd3/05-knowledge/results/pants_boundary_holonomy_20261011b.md) separates a composition’s local boundary data from its state. Here the left transfer and the stopped right state are provably distinct registers. The scalar sum marks the first on these finite fibers, not the second.

```js

const S=shapes(), res=[];
for(const [n,k,d,j] of [[56,11,43,0],[57,10,44,1],[58,7,44,3]]){
 const {G,R,pairs}=haz(S,n,k,d,j), L=G.map(g=>{let a=g.slice(0,-1),buf=[];while(a.length){buf.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return buf;});
 const sum=L.map(r=>r.reduce((a,b)=>a+b,0)), M=Math.max(...sum)+1, B=L.map(r=>Array.from({length:M+1},(_,y)=>r.reduce((x,q)=>Math.abs(x-q),y))), V=B.map(r=>r.join());
 const diff=f=>pairs.filter(([a,b])=>f(a,b)), c=Array.from({length:M+1},(_,y)=>diff((a,b)=>B[a][y]!==B[b][y]).length), top=Math.max(...c.slice(1)); let best=[0,null];
 for(let y=1;y<M;y++)for(let z=y+1;z<=M;z++){let e=diff((a,b)=>B[a][y]!==B[b][y]||B[a][z]!==B[b][z]).length;if(e>best[0])best=[e,[y,z]];}
 const eq=diff((a,b)=>V[a]===V[b]);
 res.push({n,total:pairs.length,sum:diff((a,b)=>sum[a]!==sum[b]).length,all:pairs.length-eq.length,cap:c.slice(1,8),top,y:c.findIndex((v,i)=>i>0&&v===top),best,eq,diag:eq.filter(([a,b])=>R[a][0]!==R[b][0]||R[a][1]!==R[b][1]),unique:new Set(V).size,sums:[Math.min(...sum),Math.max(...sum)]});
}
const expected=[[65,43,84,17],[24,17,77,3],[20,19,86,0]];
for(let i=0;i<3;i++){const {total,sum,all,top,y,diag}=res[i];if([total,sum,y,diag.length].join()!==expected[i].join()||sum!==all||sum!==top)throw Error("transfer census");}
if(res[2].eq.join()!=="36,47")throw Error("58-label equivalent pair");
console.log(res);
```
