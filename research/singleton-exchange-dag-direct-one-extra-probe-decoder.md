# Random access to the one-extra-probe cover of an exchange DAG

The [one-bit defect theorem](https://github.com/eliottcassidy2000/math/blob/9b40a067ced7a692fd8aa1e50443da9e30a6eebe/research/singleton-multicover-logarithmic-arbitrary-semigroup-exact-cost.md) fills the interval between successive exact levels of any complemented acyclic addition bank. Its successive-increment proof can take exponentially many steps in the input length. Here is direct access to any one of those witnesses, using O(n+E) integer additions, subtractions and comparisons after a topological ordering, plus one division and O(n) scalings for the quotient. The answer is given as compact probe multiplicities, not an unrolled read schedule.

## The increment word is a depth-first path-tree traversal

Use a topological vertex order and write an edge from each parent to each child, with no parallel edges. Choose one free root r; seed x_r=1 and y_r=0, and set all other coordinates to zero. The slack at a nonroot vertex is the sum of its parent x-coordinates minus its y-coordinate. Each increment consumes one slack and creates one slack at each child. Always increment the last slack vertex, as in the original proof.

Unfold the directed paths beginning at r into a rooted tree, with one node per path, tagged by its final vertex. Order children by decreasing topological index. The increment labels are exactly the preorder traversal, omitting the tree root. Indeed the current pending list can be read as a depth-first stack, with strictly decreasing vertex labels from top to bottom. Initially it is the root's children in decreasing order. On popping any label, all its children are strictly larger than it, and can therefore be placed ahead of everything already pending, again in decreasing order. This keeps the full stack strictly decreasing. It also explains how two paths reaching the same vertex can contribute twice without ever producing two coexisting slack tokens there.

For a diamond with edges 1→2,1→3,2→4,3→4, the increment word is 3,4,2,4. The two occurrences of 4 must remain distinct events even though either updates the same coordinate.

## Skip the subtrees, then sum the paths once

For every vertex u compute D_u=1+sum D_v over its children v, by reverse topological order. D_u is the size of the unfolded subtree at a node ending at u; the exact root normalizer is D_r, since it counts all paths from r, including its trivial path.

To get a remainder 0≤h<D_r, traverse only the boundary of the preorder prefix of size h after the root. For a next child v, if the remaining prefix has at least D_v nodes, record one **whole** subtree at v and skip it. If it has between 1 and D_v−1 nodes, record the first occurrence of v as **partial**, subtract one, and descend. All later siblings of a partially consumed subtree are outside the prefix. There is at most one partial branch at each depth. Scan children in decreasing order; given a topological ordering, the child lists can be built in that order by traversing incoming lists in descending vertex order.

Now propagate the whole-subtree counts forward: a count at u adds the same amount to each child. This counts all skipped subtree nodes by final vertex, with multiplicity from shared descendants. Only after this propagation add the partial-node counts. These are individual visited nodes, not new whole subtrees. The result is the vector y after exactly h increments; x differs by the one marked unit at r. In particular a low-coordinate histogram can be recovered without materializing the path tree or handling any smaller demand.

For level k divide by D_r. Add floor(k/D_r) copies of the exact ray generated from unit input at r to the prefix witness. If h=0 use just those exact copies; otherwise the construction uses 2k+1 probes. For a single root it is optimal at every level. For several free roots it returns a guaranteed witness within one of optimum; deciding whether some combination of exact rays beats that witness is a separate semigroup membership problem. This is not an algorithm for arbitrary signed or cyclic exchange banks.

The DAG path counts have at most O(n) bits before the scaling by the quotient. All preprocessing, prefix scans and propagation take O(n+E) integer operations. In particular the exponential walk is not a lower bound for producing a compact cover.

## Exact replay

On all 32,768 topologically ordered six-vertex DAGs, the direct prefix agrees with the literal last-slack walk in all 248,832 initial-root/prefix checks. The test permits several free roots but seeds only the first.

```js
function prefix(C,k,D){const n=C.length,b=Array(n).fill(0),p=b.slice();let u=0;for(let i=0;i<C[u].length&&k;){let v=C[u][i++];if(k>=D[v]){b[v]++;k-=D[v]}else{p[v]++;k--;u=v;i=0;}}if(k)throw Error("remaining prefix");for(let i=0;i<n;i++)for(let j of C[i])b[j]+=b[i];return b.map((x,i)=>x+p[i]);}
let checks=0;const n=6,es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);
for(let t=0;t<2**es.length;t++){const C=Array.from({length:n},()=>[]),D=Array(n).fill(1);for(let i=0;i<es.length;i++)if(t>>i&1)C[es[i][0]].push(es[i][1]);C.forEach(a=>a.reverse());for(let i=n-1;i>=0;i--)for(let j of C[i])D[i]+=D[j];let p=Array(n).fill(0),s=p.slice();for(let v of C[0])s[v]++;for(let k=0;k<D[0];k++){if(prefix(C,k,D).some((v,i)=>v!==p[i]))throw Error(`${t} ${k}`);checks++;if(k+1<D[0]){let u=s.lastIndexOf(1);if(u<0)throw Error("stuck");p[u]++;s[u]--;for(let v of C[u]){if(s[v])throw Error("collision");s[v]++;}}}}
if(checks!==248832)throw Error(checks);
```
