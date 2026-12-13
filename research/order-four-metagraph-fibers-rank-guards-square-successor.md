# The order-four metagraph fibers and a recursive square-sum run cover

The [archived census](https://github.com/eliottcassidy2000/math/blob/0f7d0c14a6d8e067d75edef5e9cad3ef6a4546f2/05-knowledge/results/metagraph_growth_20261020/enumeration.md) distinguishes the fixed-spine cube from the unrooted class set and from the complement-line multigraph. Here is the 1,1,1,5 seed, followed by a rank-aligned arithmetic refinement that has an exact recurrence at all orders.

## What the four numbers count

Fix the spine 1→2→3→4. In the three free positions (13,14,24), bit 1 reverses the arc from the forward orientation. A tiling is an ordered Hamilton path of the underlying tournament up to isomorphism of the pair. For one fixed unrooted tournament T, its isomorphism classes of presentations are the Aut(T)-orbits of its ordered Hamilton paths. This action is free since fixing an ordered path fixes all the vertices. Thus the fiber size is H(T)/|Aut(T)|.

- Mask 0: transitive, 1 path and trivial automorphisms.
- Masks 1 and 4: the two orientations of a singleton joined to a cyclic triangle. Each has three paths but the triangle rotation identifies them, giving two separate singleton fibers before merging converse.
- Masks 2,3,5,6,7: the strong four-vertex type, with H=5 and trivial automorphisms. For the representative with only 14 reversed, the paths are the forward spine and the four orders formed by partitioning the two middle vertices around the step 4→1.

Complement pairs are (0,7), (1,6), (2,5), (3,4). The ordinary unrooted multigraph has one leaf edge to each singleton and a loop on the size-five node; the loop and the transitive-leaf edge are blue, the other two black under the archived reflection convention. Merging converse changes the vertex fiber sizes to 1,2,5. None of these line edges is a path exchange inside the same tournament.

## An exact square-sum forest on consecutive numerical ranks

Now label the chart vertices by their literal spine ranks 1,…,n, and require each used arithmetic edge to have square endpoint sum. Keep only **rising** square-sum edges first. For a positive integer x its least larger square-sum neighbor is
```
F(x) = ceil(sqrt(2x+1))² − x.
```
The function F is injective. Indeed for ceiling value k, the interval of possible x is
```
ceil((k−1)²/2) ≤ x < ceil(k²/2).
```
On this interval F decreases bijectively onto consecutive integers beginning at floor(k²/2)+1 and ending at k²−ceil((k−1)²/2). The next output interval starts two after that end. The first input band begins at x=1 and its only output is 3. Thus the roots of the infinite forest x→F(x) are exactly 1,2 and floor(k²/2) for k≥3. Each component is an increasing ray.

Truncating to 1,…,n gives a path cover of the rising square-sum graph. It is **optimal**: an x with F(x)>n has no larger square-sum neighbor in the interval and must terminate a path in any increasing cover. The forest makes exactly those vertices endpoints, attaining this lower bound. In particular, for n≥3 the exact minimum number of increasing paths is
```
2 + #{k≥3 : floor(k²/2)≤n} = floor(sqrt(2n+1)).
```
The inequality floor(k²/2)≤n is equivalent to k²≤2n+1. As n grows by one, either the newcomer is a new root at a half-square or it extends precisely one current tail. No old arithmetic edge needs to change. This is a recursively coherent layer one can attach to a metagraph chart; it is a path-cover recursion, not an assertion that the tails can be joined into a square-sum Hamilton path.

Every square-sum Hamilton path using ranks 1,…,n has at least floor(sqrt(2n+1))−1 descents: split it at all descents and apply the cover bound. Thus a tournament formed by reversing fewer than that many arcs of the rank-transitive tournament cannot admit a rank-aligned square-sum Hamilton path. In particular the near-transitive endpoint family (only the arc n→1 reversed) has no such path for n≥4, even as its ordinary Hamilton-path count grows as 2^(n−2)+1. This does not obstruct other arithmetic placements on the same unrooted class.

## Graceful differences impose a different budget on the same chart

A graceful path on the same ranks is a permutation using each absolute gap 1,…,n−1 exactly once. If it has k descending steps, their total weight D satisfies
```
(n−1)(n−2)/4 ≤ D ≤ k(2n−k−1)/2.
```
The first inequality holds because total weight is binom(n,2), while signed displacement is at most n−1. The second is attained as a weight sum by taking the k largest gaps (it does not assert that such gaps form a feasible path). Hence graceful paths require at least (1−1/√2)n−O(1) descents. For a one-backward-arc rank tape there is no graceful spanning path for n≥6: the only possible descent spends n−1, leaving signed displacement (n−1)(n−4)/2. At n=6 equality with n−1 would force endpoints 1 and n, both already used on the internal return n→1; beyond n=6 the displacement is too large.

At order four the rank-guarded graceful counts by masks 0,…,7 are (0,1,0,0,1,2,0,0). Thus the five charts in the **same rigid fiber** give either zero or two graceful paths after attaching the ordered numerical ranks; on mask 5 the two are 1,4,2,3 and 2,3,1,4. It matters whether numerical labels are transported as physical vertex marks or reattached by rank after a rerooting: the former preserves the marked problem and the latter can change its solution count.

The [signed affine label reformulation](https://github.com/eliottcassidy2000/math/blob/0f7d0c14a6d8e067d75edef5e9cad3ef6a4546f2/05-knowledge/results/signed_affine_tree_labelling_20261019.md) explains the common rule for tree edges: sums propagate by reflections and signed differences by translations after the appropriate bipartite switch, with allowable vertex ranges retained. Here the exact gain is in a monotone square-sum forest, while the graceful obstruction comes from using each gap once. Neither transfers to the other by simply forgetting the labels. The bound concerns paths (one tree shape), not a proof or obstruction for arbitrary graceful tree shapes.

## Exact replay

```js
const ok=(b,m)=>{if(!b)throw Error(m)};
function perm(xs){
 return xs.length?xs.flatMap((v,i)=>perm(xs.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]];
}
function P(n,back){
 return perm(Array.from({length:n},(_,i)=>i+1)).filter(a=>a.slice(1).every((y,i)=>(a[i]<y)!==back.has([Math.min(y,a[i]),Math.max(y,a[i])].join(''))));
}
const grace=a=>new Set(a.slice(1).map((y,i)=>Math.abs(y-a[i]))).size===a.length-1;
const sq=x=>Number.isInteger(Math.sqrt(x));
const chords=['13','14','24'];
const sizes=[],gr=[];
for(let m=0;m<8;m++){
 const back=new Set(chords.filter((_,j)=>m>>j&1)), a=P(4,back);
 sizes.push(a.length);gr.push(a.filter(grace).length);
}
ok(sizes.join()==='1,3,5,5,3,5,5,5','cube');
ok(gr.join()==='0,1,0,0,1,2,0,0','order-four rank marking');
for(let n=4;n<=8;n++){
 const a=P(n,new Set([`1${n}`]));
 ok(a.length===2**(n-2)+1,'near-transitive paths');
 ok(!a.some(p=>p.slice(1).every((y,i)=>sq(y+p[i]))),'square obstruction');
 ok(n<6||!a.some(grace),'graceful obstruction');
}
const F=x=>Math.ceil(Math.sqrt(2*x+1))**2-x;
let seen=new Set();for(let i=1;i<=20000;i++){ok(F(i)>i&&!seen.has(F(i))&&sq(i+F(i)),'injective least successor');seen.add(F(i));}
for(let n=5;n<=500;n++){
 const s=Math.floor(Math.sqrt(2*n-1));
 const stops=Array.from({length:n},(_,i)=>i+1).filter(i=>F(i)>n).length;
 const rule=Math.max(n-Math.ceil(s*s/2)+1, Math.floor(s*s/2)-Math.ceil((s-1)**2/2)+1);
 ok(stops===rule&&stops===s+Number(n===Math.floor((s+1)**2/2)),'cover count');
}
const G=[1,4,2,3];ok(grace(G)&&P(4,new Set(['13','24'])).some(p=>p.join()===G.join()),'explicit graceful chart on 1..4');
console.log({sizes,gr});

```
