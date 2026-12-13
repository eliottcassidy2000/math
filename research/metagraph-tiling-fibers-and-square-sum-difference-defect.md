# The four tiling fibers and the exact square-sum difference deficit

**Proved.** The order-four fiber sizes `1,1,1,5` are endpoint-incidence counts for the complement-line metagraph. Keeping an arithmetic path mark exposes a separate obstruction: in the entire square-sum graph on `[n]`, exactly `ceil(sqrt(n+1))−1` positive differences from `1,...,n−1` are absent. In particular every square-sum spanning tree repeats at least that many differences, even if it is a path.

## Why the four fibers are 1,1,1,5

Keep the directed spine `0→1→2→3`. The nonspine chords are `a=(0,2), b=(1,3), c=(0,3)`, with a letter meaning reverse against the increasing order. For the empty mask E the board is transitive. Mask a is a directed triple followed by a singleton, and b is a singleton followed by a directed triple. All five other masks are strong: any mask containing c closes the spine, and ab gives a return route through both directed triples even without c. There is just one strong four-vertex isomorphism class. One elementary reason: take a directed 3-cycle, and the fourth vertex must beat either one or two vertices of it. Each case is unique up to rotations, and the two cases coincide by using a different directed 3-cycle (or by matching the resulting score-(1,1,2,2) boards explicitly).

For example mask c has the directed cycle `01230` and chords `0→2` and `1→3`. Its directed Hamilton paths are the four cuts of `01230` and the extra chordal path `1302` (only start 1 has two continuations). Its degrees are `(2,2,1,1)`; neither pair of equal-score vertices can be swapped by an automorphism because its internal arrow would reverse. It is therefore rigid. The two C₃ joins have three Hamiltonian paths each, identified by the triangle rotation, and the transitive board has just one. This also explains the fiber counts directly through the path involvements.

The four physical lines are
```
E  <-> abc      a <-> bc      b <-> ac      c <-> ab.
```
Thus there are three lines from the singleton fibers to the strong fiber, and one strong-to-strong loop, which contributes **two** endpoint incidences to the 5. There are four literal lines, not five; identifying a tournament with its converse merges the two C₃-with-singleton vertices and gives parallel edges. Reflecting the spine swaps a and b and fixes c; its fixed masks give the two blue lines, with the other two black. These are lines complementing *all* free chords at once, not the edges of the single-flip cube.

More generally a tiling over an unrooted isomorphism class of T is its directed Hamilton path modulo Aut(T): relabel the path onto the fixed spine, and the resulting mask is independent of exactly the automorphisms of T. The action on paths is free because fixing an ordered path fixes all vertices. Thus the fiber is `H(T)/|Aut(T)|`, the [archived inversion theorem](https://github.com/eliottcassidy2000/math/blob/222ad02650e221929c13d367e5be864a5547848d/01-canon/theorems/THM-781-hamiltonian-path-inverse-metagraph-fibre.md). The [fixed-path versus half-tiling recursion](https://github.com/eliottcassidy2000/math/blob/c839168a07727b625c28af3c2b95af0ebc646139/07-reflections/tiling-half-tiling-interlocking-recursions-codex-20260628.md) warns that a section selecting only one witness per class erases four of the five strong endpoints.

## Square sums constrain differences before choosing a path

For each d∈{1,...,n−1}, unordered pairs of vertices at difference d have possible sums
```
d+2, d+4, ..., 2n−d.
```
This is the parity-d interval centered at `t=n+1). For ε∈{0,1}, write `M_ε = min |m²−t|` over positive integers m with parity ε. Since square parity equals root parity, a difference d of parity ε is available iff
```
d ≤ n−1−M_ε.
```
For n≥3 each parity's cutoff gives exactly `(M_ε−r_ε)/2` missing differences, where r_ε is 0 or 1 according as n−1 has parity ε or not. To see the endpoints stay in range, at n≥3 one has `M_0≤n−1` from the square 4 and `M_1≤n` from square 1. The number missing is therefore `(M_0+M_1−1)/2`.

Put k=floor(sqrt(t)). If t=k², the nearest opposite-parity square is (k−1)² and the sum of the two distances is 2k−1. If `k²<t<(k+1)²`, the nearest squares of the two parities can be chosen as k² and (k+1)²: the competing midpoints are k²+1 and (k+1)²+1, and t is an integer. Their distances sum to 2k+1. This proves the stated exact deficit. The argument works on the whole ambient graph, not just a chosen witness.

**Growth rule.** When adjoining the new vertex v=n+1, no new difference appears if v is a square. Otherwise exactly one new difference appears, `2v−(floor(sqrt(v))+1)²`, from the smallest square strictly above v. The parity interval proof identifies this new value as two beyond the previous cutoff of that same parity. In particular, growing a square-sum path through a square label can work, but the added edge necessarily uses a previously *available* difference. Whether it has been *used* is another question.

For the standard graceful-tree label set `0,...,n−1`, a direct two-edge obstruction holds at all n≥3: the largest difference requires the square n−1, whereas the next difference can only have sum n−2 or n, neither of which is square. Our exact deficit concerns the `1,...,n` square-sum graph; replacing labels by labels minus one preserves differences but shifts every sum by two, so those two conventions must not be conflated. This is not an obstruction to graceful labeling of the underlying tree without the square-sum condition.

## New recursive register: availability versus use

Keep ordered witnesses above their unrooted shapes. For a directed path prefix in fixed named carriers, its sufficient continuation register is `(S,v,D)`: used vertex set S, marked tip v, and used differences D. To append w check the arc and the sum condition, then add w and the difference |v−w| to their registers. For the rainbow prefix reject already used differences; to optimize the number of distinct differences allow repeats and still update D. Forgetting D is valid for square-sum existence but not for the difference problem. The ambient availability set from the preceding theorem is an independent upper bound, not a substitute for D. This defines a recursive covering of the ordinary subset-tip path state graph by a difference register; it is not a claim of a new physical complement edge.

A concrete collision occurs on the same used set and tip:
```
6,10,15,1,3,22,14        differences 4,5,14,2,19,8
1,15,10,6,3,22,14        differences 14,5,4,3,19,8
```
Both are square-sum prefixes with distinct differences. The new vertex 11 can be appended to either by the square 25; it is a *new* difference only for the first. Beyond the toy prefixes, exact DFS shows that at n=15,16,17,25 the best square-sum Hamilton paths use every **available** difference. At n=23 there are three unoriented Hamilton paths; none uses difference 14, even though the edge 1–15 exists. The best uses 17 of the 18 available differences. This is the first distinction among these small nonempty cases between an ambient arithmetic obstruction and a genuine path-assembly obstruction.

The order-23 loss has a short forced-edge proof. Difference 14 can only be the edge 1–15. Vertex 18 has only neighbor 7, so it is an endpoint. If neither 10 nor 21 is the other endpoint, both are internal of ambient degree two; they both demand edges to 15 and exclude 1–15. If 21 is the other endpoint then the supposed 1–15 closes the cycle `1–15–10–6–19–17–8–1`, since 10, 19, 17 and 8 are internal and have ambient degree two. If 10 is the other endpoint, vertex 7 is already saturated by 18 and 9 (9 has ambient degree two), and vertex 14 is saturated by 11 and 22 (each has ambient degree two). Vertex 2 then has at most its edge to 23, which would require a third endpoint. Hence 1–15 cannot occur in any Hamilton path.

These moves complement the [square-sum/graceful exchange archive](https://github.com/eliottcassidy2000/math/blob/93d11d92b1f01fa0c9aa00a88497137cc262603c/05-knowledge/results/graceful_square_exchange_20261019.md), which tracks changing edges and endpoint freedom. A natural next test is to classify the orders at which the ambient deficit is attained, using forced-edge separators to rule out further sizes without full path enumeration.

## Replay

```js
function search(n, cap=3e6){
const adj=Array.from({length:n+1},(_,i)=>Array.from({length:n},(_,j)=>j+1).filter(j=>i!==j&&Number.isInteger(Math.sqrt(i+j))));
let count=0,cancel=false, best=-1,word=null,steps=0, u=n-Math.ceil(Math.sqrt(n+1));const path=[];
function walk(v,seen,D,T){
 if(++steps>cap){cancel=true;return;}
 path.push(v);
 if(path.length===n){if(path[0]<v){count++;if(T>best){best=T;word=path.slice();}}}
 else for(const j of adj[v])if(!(seen&(1n<<BigInt(j)))){const d=1n<<BigInt(Math.abs(v-j));walk(j,seen|(1n<<BigInt(j)),D|d,T+Number((D&d)===0n));if(cancel)break;}
 path.pop();
}
for(let v=1;v<=n&&!cancel;v++)if(adj[v].length)walk(v,1n<<BigInt(v),0n,0);
return {n,u,best,word,count,steps,cancel};
}
for(const [n,count,best] of [[15,1,11],[16,1,11],[17,1,12],[23,3,17],[25,10,19]]){
 const r=search(n);if(r.cancel||r.count!==count||r.best!==best)throw Error(JSON.stringify(r));
}
for(let n=3;n<=200;n++){
 const D=new Set;
 for(let i=1;i<=n;i++)for(let j=i+1;j<=n;j++)
  if(Number.isInteger(Math.sqrt(i+j)))D.add(j-i);
 if(D.size!==n-Math.ceil(Math.sqrt(n+1)))throw Error(n);
}
```
