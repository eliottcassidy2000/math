# Erdős 151: two middle paths already overbook a square-free partial pinch

December 22, 2026. This is a new local strengthening of the [open Petersen return argument](https://github.com/eliottcassidy2000/math/commit/d3d0e471f2e1d76a52e8d32450bfbd9a8747f0ae) and [pointwise radius argument](https://github.com/eliottcassidy2000/math/commit/52e4e0a5dd22331b836d850107e88a3476246c72). Use the same reduced degree-nine K4-free physical collar framework. The graph H of triangular modules is simple, triangle-free and, for the conclusions here, square-free. Private corners are distinct leaf stubs. We use the page cap as well as weak capacity, unlike the preceding open Petersen proof.

**Theorem.** Such H contains neither a 6-cycle nor a pentagon with a third actual pinch edge at any of its vertices. Every pentagon component is therefore an isolated 5-cycle. Every extra-center pair incident to a doubly-full site supports at most ONE named return (both directions counted). If J is the set of edges joining two cubic module vertices, J is a matching and every edge of J has at least three distinct degree-one neighboring modules. In particular

    N <= floor(5P/3),

where P is the number of private corners. This is a necessary square-free partial-pinch restriction, not a proof of unrestricted #151.

## 1. Two small patches replace the four-path saturation check

Consider two unordered middle-slot paths between disjoint actual pinch edges i=UV, x=AB. In square-free H, the intermediates of distinct endpoint pairs are distinct: sharing one intermediate with a common endpoint makes a triangle, and with no common endpoint would require degree four. If the two slots share one endpoint of i or x, their union with i,x is a pentagon plus one pendant edge. If they share no endpoint, their union is a 6-cycle. These are also exactly the patches of a 5-cycle with a third actual pinch and of a 6-cycle, respectively. The pendant edge's other endpoint is outside the pentagon because a chord would produce a triangle or square.

In either six-module patch every pair of distinct vertices is at graph distance at most three. Consequently no unlisted edge joining two of its vertices can exist in square-free triangle-free H: a new edge at distance two or three produces a triangle or square. Therefore the named exterior edge-sites (one or two at a module as its degree requires) are distinct actual physical corners, even if far endpoints coincide or some are private. Every INTERNAL edge is an actual pinch. Its two triangular modules and all four high-face neighbors are known, including the appropriate stubs. The compiler may read the matching only at internal edges, and it need not assume matching or cubicity at the remote ends of stubs.

Use all internal known low labels and all forced returns whose two intermediate edges are internal, in the same conservative compiler as before. Take the union of all forced physical adjacencies, reject K4, and reject any edge with more than four forced common neighbors, or any marked low edge with more than three. The latter cap is the exact low-arm page count in the established C4 collar and does not require every high neighbor to be another pinch.

The two patches, each with six matching bits, give respectively:

    pentagon + pendant: 64 weak-capacity survivors, 12 K4-free, 0 page-cap survivors.
    6-cycle:           64 weak-capacity survivors, 17 K4-free, 0 page-cap survivors.

Independent Set and bitset implementations agree. No forced return pair itself was assumed; this rules out the underlying patches even more generally. Here is a standalone Set replay:

```js
function test(E,n){const m=E.length;let deg=Array(n).fill(0),t=n;E=E.map(x=>x.slice());E.forEach(([u,v])=>{deg[u]++;deg[v]++});for(let i=0;i<n;i++)for(let j=deg[i];j<3;j++)E.push([i,t++]);if(deg.some(d=>d>3||d<1))throw Error(deg);let A=Array.from({length:t},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});let H=E.map(([u,v],i)=>new Set([...A[u],...A[v]].filter(j=>j!==i)));let count=0,free=0,pages=0,pass=[];for(let mask=0;mask<2**m;mask++){let M=[],O=[],L=E.map(()=>new Set),R=E.map(()=>new Set);for(let i=0;i<m;i++){let [u,v]=E[i],p=A[u].filter(j=>j!==i),q=A[v].filter(j=>j!==i);M[i]=new Map;O[i]=new Map;for(let j=0;j<2;j++){let a=p[j],b=q[j^((mask>>i)&1)],c=q[j^1^((mask>>i)&1)];M[i].set(a,b);M[i].set(b,a);O[i].set(a,c);O[i].set(c,a);L[a].add(b);L[b].add(a)}}for(let i=0;i<E.length;i++)for(let v of H[i]){let f=O[v]?.get(i),x=M[f]?.get(v);if(x===undefined||x===i||H[i].has(x)||L[i].has(x))continue;R[i].add(x);R[x].add(i)}if(R.some((r,i)=>i<m&&r.size>5-L[i].size))continue;count++;let G=H.map((h,i)=>new Set([...h,...L[i],...R[i]])),hasK=false;for(let a=0;a<E.length;a++)for(let b of G[a])if(b>a)for(let c of G[b])if(c>b&&G[a].has(c))for(let d of G[c])if(d>c&&G[a].has(d)&&G[b].has(d))hasK=true;if(hasK)continue;free++;let bad=false;for(let i=0;i<E.length;i++)for(let j of G[i])if(i<j){let p=[...G[i]].filter(k=>G[j].has(k)).length;if(p>(L[i].has(j)?3:4))bad=true}if(!bad){pages++;pass.push(mask)}}return{m,count,free,pages,pass}}
const pentagonSpoke=test([[0,1],[2,3],[0,4],[2,4],[0,5],[3,5]],6);
const cycle6=test([[0,1],[2,3],[0,4],[2,4],[1,5],[3,5]],6);
if (pentagonSpoke.count!==64 || pentagonSpoke.free!==12 || pentagonSpoke.pages!==0 ||
    cycle6.count!==64 || cycle6.free!==17 || cycle6.pages!==0)throw Error("mismatch");
console.log(pentagonSpoke,cycle6);
```

For completeness, an extra pair whose terminal is private has only one nonleaf endpoint. Two possible endpoint-slot paths would form a pentagon with a third corner at the common endpoint, BUT the third edge might be private, so the first patch argument alone does not rule it out. In the applications below the extra pair's initial site i is in J: if the terminal is private and the two slots use its same module, the pentagon formed by those two paths includes i and both cubic endpoints of i, hence has their third actual pinch edges. The pentagon-spoke veto applies there. This is all that is required: extra pairs incident to a site in J have capacity at most one. We do not claim the same for arbitrary pairs of private corners.

## 2. Eight slots now demand seven missing returns at every doubly full corner
Every pentagon in H must have all five modules degree two, else it contains the first forbidden patch. Hence every nonisolated-pentagon connected component is pentagon-free. No edge i in J belongs to such an isolated pentagon.

At i in J, all four known low labels are distinct and exhaust the ordinary low arms. As in the square-free saturation proof, an ordinary low return through i forces an actual pentagon containing i. So none of its eight possible incoming/outgoing returns is an ordinary-low return. Its only remaining allowed terminal is an extra center, which has capacity at most ONE by section 1. High-face terminals cannot occur without a square.

For each of the four adjacent pinch seams h at i, the outgoing and inverse-incoming trial together use the two other corner options at the far module of h. If that module has degree d in H, exactly 3-d of these two trials fail because the next corner is private. Every surviving trial produces a real named return (terminal private corners are permitted). Thus at least seven of the eight trials must fail. Each h contributes at most two failures. All four far modules must consequently be noncubic, and at least three must have degree one; at most one can have degree two. They are distinct, since identifying two far modules yields a triangle or square. In particular no cubic module incident to i has another cubic neighbor, so J is a matching. Its at least three degree-one neighbors per edge cannot be reused by another edge of J.

## 3. Count private corners instead of the radius of the module graph

Let n_j count degree-j modules, m=|J| and n_3=2m+s, where s counts cubic modules isolated in the induced cubic core. Let q count edges from cubic to noncubic modules. Cubic incidence counting gives q=4m+3s. The degree-one payment above gives n_1>=3m, while q<=n_1+2n_2. The count of private corners is P=3n_0+2n_1+n_2. Thus

    N = n_0+n_1+n_2+2m+s
      <= n_0+4n_1/3+5n_2/3+2m/3
      <= n_0+14n_1/9+5n_2/3
      <= 5P/3.

An isolated pentagon has no cubic vertices and also satisfies the bound. This replaces the earlier radius-only 13P/3 and 61P/3 estimates in this square-free regime.

Three transferable archive operations: [Brouwer mixed-bank separator](https://github.com/eliottcassidy2000/math/commit/a8ef51effd6c9bcceeb8011d639daef34277b0ee) preserves the actual boundary demand; [Golay shortening versus puncturing](https://github.com/eliottcassidy2000/math/commit/03664551166dc650cfb819dedfb48cfe279e99ce) distinguishes missing matching data from nonexistent physical sites; [Catalan midpoint realization](https://github.com/eliottcassidy2000/math/commit/1b53400faaa84e1b27ed2293c8e97fdba24bdb17) recovers a decisive hard bound by reinstating exact rather than surrogate constraints. In this case the decisive additional constraint is the literal page count of a common-neighbor set.

Next: use this near-independent cubic core for an actual seed-block Hall construction, and test whether the two-patch exclusions can be localized in mixed components away from square contacts.
