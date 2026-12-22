# First cross-component optimum in mixed residue trees: two joined three-vertex stars

**PROVED / finite exact minimum-size census.** Opposite to a tempting extrapolation of the matching case, the cost n+I(F) from [Erdős's mixed-sign tree law](https://github.com/eliottcassidy2000/math/blob/ea6b48b2444b3425869d80cef3d07a41c43dcb19/research/erdos-gilbreath-mixed-sign-residue-tree-optimal-phase-bank.md) does NOT force the bank to decompose into its flipped components. Cross-component pairs exist at equality, even without erasures.

## Infinite family

Take a common tree with flipped subforest F spanning every vertex, no singleton components, and all unchanged edges joining F-internal vertices (degree_F>=2). Write L for the total number of F-leaves and I=n−L. Every F-leaf has exactly one incident edge in the original tree, flipped, so it is a source in exactly one of the two charts. The leaf sets on the two charts are complementary. Now build a directed Hamilton cycle on **all L named leaves**, not separately by component. For each internal vertex choose independently one incoming and one outgoing contact to any of the L leaves.

If both charts have leaves, the global leaf cycle crosses the directed cut. If one chart has no leaves, it has at least one source (every orientation of a finite tree is acyclic); that source is internal and its designated contact to the other chart is usable because that chart contains all leaves. Thus every such bank hits every tape. It has L+2I=n+I pairs, optimal by the cited mixed-tree law. This gives at least (L−1)! L^(2I) distinct optimal labelled banks. For two or more F-components the global cycle necessarily crosses components. This explains why orienting the contracted tree away from one component cannot isolate both charts: outside flipped leaves still survive in one chart.

## Smallest witness and exact equality classification

Two 3-vertex stars with centers 0 and 3, flipped edges 01,02,34,35 and unchanged central bridge 03. L=4, I=2, sharp cost 8. The four leaves are 1,2,4,5. The lower-bound root tests in the mixed-tree law and their opposites force any optimal bank to have one leaf-to-leaf entry in every leaf row and column, no diagonal, plus one incoming and one outgoing leaf contact at each center. Thus its leaf part is a derangement of four objects. There are exactly three cases:

* six 4-cycles: all 256 choices of four contacts work, by the global-cycle argument.
* the local permutation (1 2)(4 5): all four contacts must use leaves of their own component. To see that, orient one local leaf pair entirely as sources and the other as sinks; the central bridge can choose either of the centers as the only remaining opposite-shore eligible internal endpoint. Testing both signs and both bridge orientations forces the four local contacts. All 16 local choices work by the component-local construction.
* the remaining two permutations, disjoint cross 2-cycles: take one of the cycles' two leaves as first-chart sources, the other cycle as second-chart sources. Each center is incident with one source and one sink leaf, so no center is a source in either chart regardless of the bridge. There is no crossing leaf pair. Impossible.

Hence the exact count is **1552**, only 16 of which are block-local; 1536 use cross-component pairs. A witness with all eight pairs crossing is obtained by taking an alternating 4-cycle and both contacts of each center in the opposite component. Distinct optimal-bank count by number of cross-component pairs is 0:16, 2:64, 3:256, 4:416, 5:384, 6:256, 7:128, 8:32.

Exhaustive Prüfer census of all labelled trees and all flipped-edge masks for orders 2 through 5 (2142 signed trees) finds no cross-component optimum. Thus order six is the smallest, via finite exact lower-order test, not an all-order structural claim. Replay checks below.

```js
function check(n,edges,f){
 let ids=Array.from({length:n},(_,i)=>i),D=Array(n).fill(0);
 for(let k=0;k<n-1;k++)if(f>>k&1){
  let [u,v]=edges[k];D[u]++;D[v]++;
  let old=ids[v],nu=ids[u];ids=ids.map(x=>x===old?nu:x);}
 let target=n+D.filter(x=>x>=2).length,m=1<<(n-1),full=(1<<m)-1;
 let masks=Array(n*n).fill(0),opts=Array.from({length:m},()=>[]);
 for(let x=0;x<m;x++){let o=0,p=0;
  for(let k=0;k<n-1;k++){let [i,j]=edges[k];o|=1<<((x>>k&1)?i:j);p|=1<<(((x^f)>>k&1)?i:j)}
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(!(o>>i&1)&&!(p>>j&1)){masks[i*n+j]|=1<<x;opts[x].push(i*n+j);}
 }
 for(let z=0;z<n*n;z++)if(masks[z]&&ids[Math.floor(z/n)]!==ids[z%n]){
  let seen=new Set();function rec(cover,depth){
   if(cover===full)return true;if(!depth)return false;
   let key=cover+":"+depth;if(seen.has(key))return false;seen.add(key);
   let choices=null;for(let x=0;x<m;x++)if(!(cover>>x&1)){let list=opts[x];if(choices===null||list.length<choices.length)choices=list;}
   return choices.some(j=>rec(cover|masks[j],depth-1));
  }if(rec(masks[z],target-1))return true;
 }return false;
}
let checked=0;
for(let n=2;n<=5;n++)for(let code=0;code<n**(n-2);code++){
 let seq=[],v=code;for(let k=0;k<n-2;k++){seq.push(v%n);v=Math.floor(v/n)}
 let deg=Array(n).fill(1);for(let x of seq)deg[x]++;
 let edges=[];for(let x of seq){let u=deg.indexOf(1);edges.push([u,x]);deg[u]--;deg[x]--}
 edges.push(deg.flatMap((x,i)=>x===1?[i]:[]));
 for(let f=0;f<1<<(n-1);f++){checked++;if(check(n,edges,f))throw Error("small counterexample");}
}
if(checked!==2142)throw Error(checked);
const E=[[0,1],[0,2],[3,4],[3,5],[0,3]], F=15,L=[1,2,4,5],hist={};
function* perm(a){if(!a.length){yield [];return}
 for(let i=0;i<a.length;i++)for(let p of perm(a.filter((_,j)=>j!==i)))yield[a[i],...p]}
for(let P of perm(L))if(P.every((x,i)=>x!==L[i]))
 for(let a of L)for(let b of L)for(let c of L)for(let d of L){
 let B=L.map((x,i)=>[x,P[i]]).concat([[0,a],[b,0],[3,c],[d,3]]);
 let good=true;for(let x=0;x<32&&good;x++){let o=0,p=0;for(let k=0;k<5;k++){let [i,j]=E[k];o|=1<<((x>>k&1)?i:j);p|=1<<(((x^F)>>k&1)?i:j)}
 good=B.some(([i,j])=>!(o>>i&1)&&!(p>>j&1));}
 if(good){let k=B.filter(([i,j])=>(i<3)!==(j<3)).length;hist[k]=(hist[k]??0)+1;}
}
if(JSON.stringify(hist)!=='{"0":16,"2":64,"3":256,"4":416,"5":384,"6":256,"7":128,"8":32}')throw Error(JSON.stringify(hist));
```

## Archive transfers

* [S213 endpoint-half-bound equality](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/session213/cycle-arithmetic/EQUALITY.md) isolates equality via paths outside the inherited injection. Here a cross-component cycle is outside the blockwise equality construction; the root count alone does not classify it.
* [Isolated cut-history query components](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/cut_history_query_lower_bound_isolated_components.md) uses genuinely disjoint chord banks and outside information to justify addition. In the present model the two-chart surviving exterior leaves prevent such conditioning from forcing a block-local bank.
* [THM-3007 dyadic extractor block rigidity](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/01-canon/theorems/THM-3007-dyadic-block-rigidity-for-critical-run-extractors.md) distinguishes geometry from deadline; here minimum cost does not determine geometric support, and cross-block compensation is explicit.

This is a local CRT phase-board statement, not a claim of actual consecutive-prime realization or the Gilbreath conjecture.
