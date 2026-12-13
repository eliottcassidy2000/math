# A same-order page-clone budget for Erdős #600

The [two-rail prism move](ramanujan_erdos600_two_rail_cyclic_prism_and_exact_exterior_matching_20261213.md) keeps reusable tips. When tips are not separately available, one can instead retire complete old pages and recycle their vertices as tips. This gives a necessary degree condition on *arbitrary* near-extremizers, unlike assuming an induced rail patch. Compare the [endpoint-cover theorem](https://github.com/eliottcassidy2000/math/commit/d0e43de4620c889ce7f917c2479e98a921848d73) and [the high-witness private-tip grids](https://github.com/eliottcassidy2000/math/commit/7d5ea6c1ff87923e3b5db4646de1e3ec9fb6dc7d). None of these conditions alone forces an asymptotically growing gain.

## Same-order cloning of distinct donors

Let H be an n-vertex graph with exactly one triangle per edge. Let S and D be disjoint equally large sets of victim and donor vertices. Write T(S) for the number of old triangles meeting S, and H_S for the one-page graph obtained by deleting all **three** edges of every such triangle. Leave the vertices of S in place, now isolated. Choose a bijection S→D and clone each donor's neighborhood in H_S onto its corresponding isolated vertex, with no edges between clones.

The result is an n-vertex graph with one or two pages per edge. A new triangle contains exactly one clone. Each new edge has its page because each donor edge in H_S has a surviving triangle, and its donor-neighbor graph is a matching. An old edge can gain only a triangle copied from its unique old triangle, and the would-be original third vertex has been copied at most once. Thus no edge has zero or three pages. The gain is exactly
```
sum_(u in D) d_(H_S)(u) − 3 T(S).
```
If the initial graph has a prescribed cyclic orientation on its old triangles, copying the donor arrow directions preserves every remaining arrow and makes all new triangles cyclic.

For one victim v and one donor u, the gain is **d(u)−3d(v)/2−2[uv∈E]**. There is exactly one affected triangle incident to u if uv is an edge, and none otherwise. Writing g=F_2(n)−|E(H)|, where F_2 is the cap-two maximum with every edge covered, gives the degree constraint
```
Δ ≤ 3δ/2 + g + 2
```
for all such hosts; the +2 drops for a nonadjacent maximum–minimum pair. A bounded-gap extremizer sequence with unbounded maximum degree therefore has minimum degree at least (2/3−o(1)) of the maximum. This doesn't rule out high-degree near-regular obstructions.

For several victims, let T_3(S) count triangles wholly within S. The three-edge retirement costs exactly 3/2 of the degree sum on S, minus 3 times (e(S)−T_3(S)). A donor loses two edges per retired triangle containing it; the sum of these incidence counts is at most e(D,S), because each gives an old donor-to-victim edge in a unique page. Consequently
```
g ≥ sum_D d − (3/2)sum_S d + 3e(S) − 3T_3(S) − 2e(D,S).
```
This names a different next test: find a set of relatively low-degree victims with many *shared* pages and a group of high-degree donors with few lost crossings. Treating each retired vertex as an independent cost misses the e(S) correction. The construction remains valid when the donors share neighbors, since sharing an entire supportive edge would already violate cap one. These are same-order marked inequalities, not a solution of either limit of [Erdős #600](https://www.erdosproblems.com/600).

## Replay

The code checks all one- and two-victim replacements on a windmill, a cycle of triangles, and the fifteen-site Kneser graph, including the exact edge gain and every final book (9,352 checks).

```js
const key=(a,b)=>a<b?a+":"+b:b+":"+a;
const adj=(E,a,b)=>E.has(key(a,b));
function check(N,E,t,S,D){
 let dead=t.filter(T=>T.some(v=>S.includes(v))),A=new Set(E);
 for(const T of dead)for(let i=0;i<3;i++)A.delete(key(T[i],T[(i+1)%3]));
 let ins=0,F=new Set(A);
 for(let i=0;i<S.length;i++)for(let u=0;u<N;u++)if(adj(A,D[i],u)){F.add(key(S[i],u));ins++;}
 if(F.size!==E.size-3*dead.length+ins)throw Error("gain");
 for(const k of F){let [a,b]=k.split(":").map(Number),w=0;for(let u=0;u<N;u++)w+=+(adj(F,a,u)&&adj(F,b,u));if(w<1||w>2)throw Error("cap");}
}
let B=[[8,[[0,1,2],[0,3,4],[0,5,6]]],[8,[[0,1,2],[2,3,4],[4,5,6],[6,7,0]]]];
const X=Array.from({length:6},(_,i)=>i),duads=X.flatMap(a=>X.filter(b=>a<b).map(b=>(1<<a)|(1<<b)));
B.push([15,duads.flatMap((a,i)=>duads.flatMap((b,j)=>j>i&&!(a&b)?duads.flatMap((c,k)=>k>j&&!(c&(a|b))?[[i,j,k]]:[]):[]))]);
let cases=0;
for(const [N,t] of B){let E=new Set(t.flatMap(([a,b,c])=>[key(a,b),key(b,c),key(c,a)]));
for(let v=0;v<N;v++)for(let u=0;u<N;u++)if(u!==v){check(N,E,t,[v],[u]);cases++;}
for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=0;c<N;c++)for(let d=c+1;d<N;d++)if(new Set([a,b,c,d]).size===4){
 check(N,E,t,[a,b],[c,d]);cases++;
}}
console.log({cases});
```
