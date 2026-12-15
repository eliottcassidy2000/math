# Laminar root-swap graphs are tree-closure graphs

Extending the [named probe-bank criterion](https://github.com/eliottcassidy2000/math/blob/93f11e3378f6977775e8e2f62dada0b7d7c13776/research/split-norm-named-root-optimal-probe-bank.md): pair feasibility does not need to be checked by trying every pair of leaves. The swap graph is a rooted-forest comparability graph (also called trivially perfect), after keeping the named vertices and replacing repeated equal allowed balls by chains.

Take a known histogram of root leaves, and a feasible set of named allowed balls. Use the full laminar tree, including the individual occupied leaves, and define the slack s(V) of a node V as its leaf capacity minus the number of labels whose allowed ball lies in V. All slacks are nonnegative by feasibility. A zero-slack node is tight. A leaf inside A is *open from A* if it has positive capacity and it lies in no tight strict descendant of A. A ball is active if it has at least two distinct open leaves.

**Exact edge rule.** For labels with allowed balls A⊆B, their swap is feasible iff A is active and every node on [A,B) has positive slack. For equal balls the path test is empty; incomparable allowed balls have no edge.

Necessity is direct: both assigned leaves must lie in A. Below A, every path for an incoming label must avoid tight nodes. If A⊊B, a label from outside each node on [A,B) enters it, which needs one slack.

For sufficiency the histogram feasibility conditions after placing the two labels are: each strict descendant of A containing one selected leaf needs one unit of slack; a strict descendant containing both needs two; and [A,B) needs one if A⊊B. Let U be the smallest common ancestor of *all* open leaves of A. Pick two open leaves in different children of U, so that the strict nodes of A containing both are precisely the path from U up to A, excluding A. Every one of these nodes has slack at least two. To see this, assign all labels whose balls lie in A except the one being placed at A (or both if A=B), using the restriction of any feasible assignment. There remain s(A)+1 unfilled slots if A⊊B, or s(A)+2 if equal. This is at least two, since A passes the path test in the strict case. All leftover slots are on open leaves: every tight strict descendant is filled by its own labels. If a strict node on the shared path had slack one, it would contain **every** open leaf yet could have at most one unfilled slot, a contradiction. Thus the two leaves meet all residual feasibility conditions, and swapping them changes none of the conditions. This proof distinguishes capacity units from distinct leaves; two remaining copies at one leaf alone cannot create a swap.

## Read and fault budgets directly from the tree

Cut the edge from each tight node to its parent. Within each component, open leaves of a smaller ball are also open from a larger containing ball. Drop inactive named labels (isolated vertices). Link each remaining ball with labels to its nearest remaining **labeled** ancestor, and replace equal-ball labels by a chain, attaching lower balls to the bottom of the chain. Remaining labels are adjacent exactly when one is an ancestor of the other. The clean optimal probe count is **number of remaining labels minus number of forest leaves**: a largest antichain picks all forest leaves. Inactive labels cost nothing in the original probe-bank model.

If f wrong returns and u erasures are allowed, put δ=2f+u+1. For a node v and its smallest ancestor repetition count a, compute
```
Cost_v(a) = min over max(0,δ−a)≤x≤δ of
            [x + sum_children Cost_child(min(a,x))].
```
Start roots at a=δ. This is exact because every earlier ancestor is adjacent: only the smallest prior count can constrain x. Costs larger than δ are never necessary. Runtime of this dynamic program is O(number of active labels × δ²), after constructing the forest. These are fixed named reads with distinct symbol positions, not arbitrary linear pools.

**Scope and replay.** Checked the edge criterion against full assignment enumeration on 9,000 deterministic small histograms (63,353 label pairs). The target is finite reconstruction after a known split root histogram, not a claim that the original Lean norm supplies split roots or tagged return paths.

The [marked staircase translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md), [marked-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), [Rule 90 versus tiling count](https://github.com/eliottcassidy2000/numerology/blob/main/153/rule90-frame-pairs-and-three-scc-tilings.md), and [reconstruction frontier](https://github.com/eliottcassidy2000/each-problem/blob/main/problems/gauss-frontier.ndjson) suggested reading the actual named state. The neighboring fixed-layout problem has the same caution: [shared coefficient pools](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-row-pool-height-mixed-small-large-prime-bank.md) and [A203069's admissible frontier](https://github.com/eliottcassidy2000/translations/blob/main/additive-seam/a203069-odd-sum-frontier-and-empty-direction-closure.md) keep the constraints that permit a move, not merely the final histogram. See [mixed-precision norm gluing](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/mixed-precision-unipotent-norm-gluing.md) and the [cap-four archive match](https://github.com/eliottcassidy2000/numerology/blob/main/4/1797257298-reversal-window-and-cap-four-clock.md) for separate budget questions, not a transfer of the laminar hypothesis.

## Replay
```js
const masks=[1,2,4,8,3,12,15];
function incl(a,b){return (a&b)===a;}
function pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
let seed=2015;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;}
let instances=0,checks=0;
for(let run=0;run<9000;run++){
 const n=2+rand(5),A=Array.from({length:n},()=>masks[rand(masks.length)]),c=[0,0,0,0];
 for(const a of A){let opts=[0,1,2,3].filter(i=>a>>i&1);c[opts[rand(opts.length)]]++;}
 const slack={};for(const a of masks)slack[a]=c.reduce((s,t,i)=>s+((a>>i&1)?t:0),0)-A.filter(b=>incl(b,a)).length;
 function free(a){let t=a;for(const b of masks)if(a!==b&&incl(b,a)&&slack[b]===0)t&=~b;return t&c.reduce((s,n,i)=>s+(n?1<<i:0),0);}
 const observed=new Set();
 function visit(i,h,left){
  if(i===n){for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)if(h[x]!==h[y]&&(A[x]>>h[y]&1)&&(A[y]>>h[x]&1))observed.add(x*n+y);return;}
  for(let j=0;j<4;j++)if(left[j]&&(A[i]>>j&1)){left[j]--;h.push(j);visit(i+1,h,left);h.pop();left[j]++;}
 }
 visit(0,[],c.slice());instances++;
 for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){
  let a=A[x],b=A[y];if(incl(b,a))[a,b]=[b,a];
  const want=incl(a,b)&&pop(free(a))>=2&&!masks.some(v=>v!==b&&incl(a,v)&&incl(v,b)&&slack[v]===0);
  if(want!==observed.has(x*n+y))throw Error(JSON.stringify({A,c,x,y,want,[x*n+y]:observed.has(x*n+y)}));
  checks++;
 }
}
console.log({instances,checks});
```
