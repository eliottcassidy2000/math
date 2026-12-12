# An exact residue-tree budget for many marked Cartier poles

Take distinct $a_1,\ldots,a_s\in 1+p\mathbb Z_p$ at a common depth $w=v_p(a_i-1)>0$. At $p=2$ assume $w\ge2$. A shared reciprocal denominator must store all the original roots $a_i$. At positive stride level $j$, the marked nodes $a_i^{p^j}$ have depth $w+j$ and their excess pair depths
$$\Delta_{ik}=v_p(a_i-a_k)-w\qquad(i\ne k)$$
are identical at every level. These excess depths are the heights of common ancestors of the leaves of one finite rooted ultrametric tree, with bottom height zero and a leaf matched exactly valued at infinity.

**Result.** Compute a finite sorted list $G_v$ at every subtree $v$. At a leaf the list is $[0,\infty]$. At an internal vertex with incoming length $\ell_v$, merge the children's finite entries, with repetitions, in increasing order to form $Q_v$. With zero-based indices set
$$G_v(n)=Q_v[n]+n\ell_v$$
for $0\le n<$ the number of leaves of $v$, and set the final entry to infinity. The root's list is the exact best worst-case bonus obtainable from each number of stored poles at one level. A **single nested order** of store locations realizes all these optima.

For a degree-$r$ bank, $r\ge s$, begin at level one with remaining budget $m=r-s$ and baseline $B=rw+m$. For target valuation $E$:
- If $B\ge E$, the target is met.
- Otherwise allocate the least $n$ with $G_{\rm root}(n)\ge E-B$. If $n>m$, the target is impossible. If not, replace $m$ by $m-n$, then $B$ by $B+m$, and repeat.

This is an exact decision procedure, even allowing unsplit competitors. Every feasible target is attained by a split bank. Binary search gives the optimum valuation, and the common number of denominator powers at precision $p^e$ is its reciprocal price $\lceil e/E_{\max}\rceil$.

## Why the merge, not a search over allocations, suffices

First fix a single shell. All available stored locations can be taken to be the marked leaves. A root at shell depth can be moved to a marked query maximizing its distance valuation: for any other query the new valuation is no smaller, by ultrametricity. A root at a different depth may be rounded upward to the next available depth, as in the two-mark case; an actual root at the center may be treated as an unused slot. Roots initially equal to the required marks stay fixed. This projection works over an algebraic closure and only increases all tested values.

With $n$ chosen leaves in the subtree, every root-to-query common path in the subtree pays the incoming edge, hence the common charge $n\ell_v$. Inside the node, roots sent to one child have zero further contribution in the other children. To achieve an additional target $t$, child $c$ requires exactly as many roots as it has finite list entries strictly below $t$. Child requirements add. Thus the least $n$ meeting $t$ is the number of entries below $t$ in the merged list. Equivalently, the largest $t$ with $n$ roots is entry $n$ of that list, counting from zero. The proof works when some minima tie. Removing one first remaining entry from a child with smallest current value extends its optimal placement by one, so the optima really are nested. The recursion handles repeated choices of the same leaf as competitors; its optimum never needs them.

Across levels the baseline at level $j$ is the sum of the smaller depths of each stored root and the query. It increases by the as-yet-unspent number of roots per stride. The earliest feasible allocation minimizes spending at each level and thereby weakly increases every later baseline. Inductively any feasible competitor has at most the greedy baseline before each active level, so must spend at least the greedy amount there. Once the baseline meets the target, it never drops, so surplus slots can be used anywhere at or after that level. This proves the outer test.

## Example and scope

Take four marks in two pairs, with excess depths 2 and 5 within the pairs and zero across. At $p=3,w=1$ one realization is $4,4+3^3,7,7+3^6$. The root list is $[0,0,2,5,\infty]$: one stored mark in each pair earns 2; the third mark should finish the shallower pair, leaving the other pair covered at 5. A single nested order is optimal for all budgets. This agrees with the two-mark rule $[0,\delta,\infty]$.

- [The two-pole shell law](https://app.slack.com/archives/C0CR5PHT4LR/p1797064926718789) supplied the local sharing criterion and the idea of snapping to a marked query.
- [Hardy's weighted Pascal extinction hierarchy](https://github.com/eliottcassidy2000/math/blob/e10ff5b433fef29b527bbc7b059005f1b87b6d33/05-knowledge/results/hardy_gilbreath_weighted_extinction_hierarchy_20261212.md) suggests separating a local hierarchy from the later budget calculation. Here subtree budgets add and the resulting order is nested, whereas Pascal support optima need not be.
- [Fermat's distinct-residue cost](https://github.com/eliottcassidy2000/math/blob/3b307450286b7f8ac4204f2f9cd1f13b54465959/05-knowledge/results/fermat_cartier_residue_orbit_degree_budget_20261212.md) explains the complementary case in which no sharing occurs between residue orbits.

The shared common-depth hypothesis matters: marks at differing initial depths can enter overlapping shells with changing cluster membership. This is a local linear denominator calculation, not actual prime contraction. The replay enumerates all allocations, including repetitions, for 252 small weighted trees.

```js
function replay(){
const I=Infinity;
function table(v){
 if(!v.children)return [0,I];
 const lists=v.children.map(table),m=lists.reduce((z,a)=>z+a.length-1,0);
 const queue=lists.flatMap(a=>a.slice(0,-1)).sort((a,b)=>a-b);
 return Array.from({length:m+1},(_,j)=>j===m?I:queue[j]+j*v.len);
}
function brute(v){
 let leaves=0;const lca=[];
 function down(x,base){if(!x.children){lca[leaves]=[];return [leaves++];}
  const h=base+x.len, arr=x.children.map(y=>down(y,h));
  for(let i=0;i<arr.length;i++)for(let j=i+1;j<arr.length;j++)for(const a of arr[i])for(const b of arr[j])lca[a][b]=lca[b][a]=h;
  return arr.flat();
 }
 down(v,0);for(let i=0;i<leaves;i++)lca[i][i]=I;
 const best=Array(leaves+1).fill(-1),vs=[];
 function scan(j,n){if(j===leaves){const scores=lca.map(row=>row.reduce((s,z,k)=>s+(vs[k]===0?0:z*vs[k]),0));best[n]=Math.max(best[n],Math.min(...scores));return;}
   for(let c=0;c<=leaves-n;c++){vs[j]=c;scan(j+1,n+c);}
 }
 scan(0,0);return best;
}
const branch=(len,...children)=>({len,children}),leaf={};
let seed=42;function roll(m){seed=(seed*48271)%2147483647;return seed%m;}
function make(k,len){if(k===1)return leaf;let a=1+roll(k-1);return branch(len,make(a,1+roll(8)),make(k-a,1+roll(8)));}
let cases=0;
for(let n=2;n<=8;n++)for(let j=0;j<36;j++){
 const v=make(n,roll(5));if(table(v).join()!==brute(v).join())throw Error('tree');cases++;
}
const v=branch(0,branch(2,leaf,leaf),branch(5,leaf,leaf));
return {cases,example:table(v),exampleB:table(branch(0,branch(1,leaf,leaf),branch(2,leaf,leaf),branch(5,leaf,leaf)))};

}
console.log(replay());
```
