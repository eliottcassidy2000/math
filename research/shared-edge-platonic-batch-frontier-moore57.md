# One oblivious erasure: Platonic graphs and the conditional Moore bound

This follows the [cycle and Petersen calculation](https://github.com/eliottcassidy2000/math/blob/e2b5849ace678f545aa7c06c98b0a0022e5edd31/research/shared-edge-cycle-randomized-one-erasure-exact-budget.md) and the [deterministic physical b-matching test](https://github.com/eliottcassidy2000/abstract-structures/blob/2c7c74bd88f1cece3558319bfbd3553d434d6dcb/concepts/cut-codes/shared-edge-erasure-two-batch-exact-bmatching.md). The center gives 0 on all edges; a vertex rival gives 1 on its incident edges. At most one named erasure is chosen before the private coins. Every submitted query costs one, without rereading. No lie or XOR is used.

## Exact batch recurrence

Suppose the graph is simple, edge transitive, has 2m vertices, E edges, minimum degree at least 2, and has a perfect matching. Draw a uniform erased edge on the center for a lower bound. For an upper bound apply a uniform automorphism to an average-optimal deterministic policy. Seeing a live 1 can only shorten the policy for a rival, compared with the center with the same erasure. No erasure is no worse for the policies constructed here.

If the all-live path takes more than m queries, every erased-edge run costs at least m+1: it either follows that path or pays for one erased query and at least m live queries. Otherwise the live path is a perfect matching. With r total batches this matching must be read in at most r−1 nonempty batches: if the final permissible batch on the live path contains an edge and that edge is erased, its two endpoints remain uncovered and there is no reserved batch. Wasted/empty batches can only reduce the number usable.

Let A be the live matching prefix, B the next nonempty batch of disjoint matching edges, and P(A) the perfect matchings containing A. Require P(A∪B) nonempty. An edge e∈B is *forced in this batch* if every matching in P(A∪(B−{e})) uses it. If this edge is erased, m live queries suffice exactly when it is not forced, since m live edges must form a perfect matching containing all the other observations. Then the total is m+1. If it is forced, m+2 is necessary and sufficient: finish the baseline matching except e and buy one other incident edge at each of e's endpoints. Those two rescues are distinct by simplicity and are neither previously read nor baseline edges. The tail fits in the very next batch since the error is spent.

Write f(A,B) for the number of forced edges and F(A,k) for the minimum remaining sum of these counts with at most k live batches. For a complete A it is zero, and F(A,1)=m−|A|. For k>1 minimize f(A,B)+F(A∪B,k−1) over B as above. Exact randomized cost with r≥2 batches is
```
m + (m + F(∅,r−1))/E.
```
Indeed exactly m possible erased edges hit the all-live matching. The result is at most m+1 since E≥2m. Unrestricted feedback uses k=m; refining a batch cannot increase its forced count, since a single edge has fewer live constraints when read earlier.

## Exact replay

The entries are f=F(∅,k), for k=1,2,… with the last entry repeated thereafter. The policy needs k+1 total batches, including its repair slot.

| Graph | m | E | # perfect matchings | force counts f |
|---|---:|---:|---:|---|
| Tetrahedron | 2 | 6 | 3 | 2, 1 |
| Cube | 4 | 12 | 9 | 4, 2, 1 |
| Octahedron | 3 | 12 | 8 | 3, 1 |
| Icosahedron | 6 | 30 | 125 | 6, 2, 1 |
| Dodecahedron | 10 | 30 | 36 | 10, 6, 5, 4, 3 |
| Petersen | 5 | 15 | 6 | 5, 3 |

Dodecahedron needs six batches to attain the feedback limit 10+13/30; Petersen needs three to attain 5+8/15. They agree at three forced edges with full feedback, but this hides very different round behavior. Even the other cubic solids differ: tetrahedron stabilizes in three total batches, cube in four. Hence neither degree 3 nor the 3→5 change in face length alone determines the threshold. The governing geometry is alternating even polygons: two perfect matchings differ by disjoint alternating even cycles; the live prefix blocks the cycles touching its fixed vertices. In particular if there is no 4-cycle, the last two matching positions are forced even with full feedback. The odd Moore cycle C5 is outside the even-order recurrence and has the previously proved 19/5 versus 18/5.

```js
const ring=(n,s=1,o=0)=>Array.from({length:n},(_,i)=>[o+i,o+(i+s)%n]);
const gp=(n,s)=>[...ring(n),...ring(n,s,n),...Array.from({length:n},(_,i)=>[i,i+n])];
const complete=n=>Array.from({length:n},(_,i)=>Array.from({length:i},(_,j)=>[j,i])).flat();
const ico=[...ring(5),...ring(5,1,5),...Array.from({length:5},(_,i)=>[[i,i+5],[i,5+(i+4)%5],[i,10],[i+5,11]]).flat()];
function solve(n,E){
const adj=Array(n).fill(0);for(const [u,v] of E){adj[u]|=1<<v;adj[v]|=1<<u}
const C=new Map([[0,1]]);
function count(s){if(C.has(s))return C.get(s);const u=31-Math.clz32(s&-s);let val=0;for(let h=adj[u]&s;h;h&=h-1)val+=count(s^(1<<u)^(h&-h));C.set(s,val);return val;}
const F=new Map([[0,[0,[]]]]);
function dp(s){if(F.has(s))return F.get(s);
const total=count(s);let best=[Infinity,[]];if(total)for(const [u,v] of E){const e=(1<<u)|(1<<v);if((s&e)!==e)continue;
const rem=s^e,k=count(rem);if(!k)continue;
const [f,ord]=dp(rem),forced=+(k===total);if(f+forced<best[0])best=[f+forced,[[u,v,forced,total],...ord]];}
F.set(s,best);return best;}
const s=(1<<n)-1;const [f,order]=dp(s);return {n,E:E.length,M:count(s),f,order};}
const inputs=[["tetra",4,complete(4)],["cube",8,gp(4,1)],["octa",6,complete(6).filter(([u,v])=>v-u!==3)],["dodeca",20,gp(10,2)],["ico",12,ico],["petersen",10,gp(5,2)]];
const result=Object.fromEntries(inputs.map(([name,n,E])=>[name,solve(n,E)]));

function grouped(n,E){
 const adj=Array.from({length:n},()=>[]);E.forEach(([u,v],i)=>{adj[u].push([v,i]);adj[v].push([u,i]);});
 const P=[];
 function list(s,m){if(!s){P.push(m);return}const u=31-Math.clz32(s&-s);for(const [v,i] of adj[u])if(s&(1<<v))list(s^(1<<u)^(1<<v),m|(1<<i));}
 list((1<<n)-1,0);
 const pc=x=>{let z=0;while(x){x&=x-1;z++}return z};
 const A=new Map();
 function groups(a){
 if(A.has(a))return A.get(a);
 const p=P.filter(m=>(m&a)===a), out=new Map();
 for(const m of p){const z=m^a;for(let b=z;b;b=(b-1)&z)if(!out.has(b)){
 let f=0;for(let k=b;k;k&=k-1){const e=k&-k, c=b^e;if(!p.some(q=>(q&c)===c&&!(q&e)))f++;}
 out.set(b,f);
 }}
 A.set(a,out);return out;
 }
 const D=new Map();
 function Dp(a,k){const rem=n/2-pc(a);if(!rem||k===1)return rem;const key=a+2**30*k;if(D.has(key))return D.get(key);let best=rem;for(const [b,f] of groups(a))best=Math.min(best,f+Dp(a|b,k-1));D.set(key,best);return best;}
 return Array.from({length:n/2},(_,i)=>Dp(0,i+1));
}
const batches=Object.fromEntries(inputs.map(([name,n,E])=>[name,grouped(n,E)]));
console.log(result,batches);
```

## A conditional degree-57 Moore result without symmetry assumptions

For a hypothetical Moore graph G of degree 57 and diameter 2, n=3250, m=1625, E=92625. Since adjacent vertices have no common neighbor and nonadjacent distinct vertices have exactly one, its adjacency matrix satisfies A²+A=56I+J. Off the constants its eigenvalues are 7 and −8. The Laplacian cut bound therefore gives |δ(S)|≥50s(1−s/3250) for s=|S|. For 3≤s≤1625 this is ≥75, and smaller nonempty sets have at least 57 cut edges directly. By complement symmetry every nontrivial cut has size ≥57.

Thus x_e=1/57 belongs to the perfect matching polytope by [Edmonds's theorem](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn1-2p125_A1b.pdf): vertex sums are one and every odd cut has weight ≥1. Draw a matching from a convex decomposition of x. In two batches query the whole matching, then, if its erased edge was encountered, rescue its two endpoints separately. For every erase location the cost on the center is exactly 1625+2/57 in expectation. The uniform-erasure lower bound from the recurrence proof never required transitivity, and a minimum live two-batch path forces every edge in its one live batch. Therefore this two-batch optimum is exact, conditional on existence.

Under full feedback the lower bound is 1625+(1625+2)/92625 by absence of 4-cycles. For a strict improvement over two batches, randomize the first edge within the sampled matching and read it alone. Every edge is avoidable in some perfect matching since its marginal is 1/57. If that first edge is erased, use such a matching; otherwise continue as above (later erasures have the two-endpoint repair). This gives upper bound 1625+(3250−1)/92625 already in three batches. No automorphism or enumeration of the hypothetical graph is assumed.

This has not decided existence, Collatz, Gilbreath, or any pooled-cut problem.
