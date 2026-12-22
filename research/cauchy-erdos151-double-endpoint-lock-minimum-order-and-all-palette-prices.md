# Erdős #151: minimum order of double-endpoint forcing and all palette prices

Dec 22, 2026. Extends [Gauss's all-size lollipop theorem](https://github.com/eliottcassidy2000/math/commit/aa3151411acabecb949b198f1401a3e7d6caf36d) and [Neményi's eight-vertex five-flip gadget](https://github.com/eliottcassidy2000/math/commit/73d0bf8de89ee7d76021fad9d77bf98f15f1fc0c). A double-endpoint lock is a legal NAE edge palette in which a specified edge uv cannot be switched by changing only edges incident to u, nor by changing only edges incident to v. This is a local repair obstruction, not a counterexample to #151.

## Sharp minimum order and degree-five equality host
A double-endpoint lock in a K4-free graph needs at least EIGHT vertices, irrespective of the maximum degree. Indeed both endpoint links must be nonbipartite; a bipartite link has a proper coloring and its complement, which can give the required edge either bit. Every endpoint link is triangle-free under K4-freeness, hence both need at least five vertices. Neither endpoint can be universal: if u is universal, G-u is triangle-free, so the link of v is a star with center u (the remaining neighbors of v are independent). Suppose |G|<=7. These facts force |G|=7 and both endpoints to have degree exactly five. Each of their triangle-free nonbipartite links on five vertices is a C5. Therefore the common-neighbor set of u,v has size exactly two, the neighbors of v in the link at u. But then |N(u) union N(v)|=5+5-2=8, contradiction.

At order 8 and maximum degree 5 both links are again C5, exactly two common neighbors x,y, and all eight vertices lie in the union. The required two three-edge private paths and shared edge are forced up to names:
```
edges: uv, ux,uy,vx,vy, ua,ub,vc,vd, xa,ab,by, xc,cd,dy
triangles: uvx,uvy,uxa,uab,uby,vxc,vcd,vdy.
```
This is Neményi's construction. Every order-eight degree-five double lock contains this same graph (additional edges can only run between {a,b} and {c,d}; they do not create or remove the forcing cycles). The edge-minimal host is therefore unique up to isomorphism. The maximum degree is five, page cap two, and the host is K4-free.

## Exact prices across ALL locked palettes of the minimal host
By global complement take the old uv color 0, requested new color 1. The single-bit lollipop theorem forces the two C5 rim color patterns to be alternating with both incident rim colors at the marked vertex equal to 1. Since a C5 has no other odd lollipop on its five vertices, this gives fixed ones ux,uy,vx,vy,ab,cd, fixed zeros uv,xa,by,xc,dy. The only legal unspecified spokes are the two pairs (ua,ub), (vc,vd), each in {00,10,01}. Every one of these nine palettes has the double lock. Thus the complete locked family contains 18 palettes including complements.

For the table let code 0=00, code 1=10 (left named spoke one), code 2=01. Entries are (minimum number of edge changes, number of minimum final palettes) for the forced switch of uv. All other edge changes are allowed anywhere in the host.
```
         right 0    right 1    right 2
left 0    5,14       4,3        4,3
left 1    4,3        4,4        3,1
left 2    4,3        3,1        4,4
```
In particular two of nine palettes cost 3, six cost 4, and one costs 5. The minimum order obstruction is not automatically a five-flip obstruction: the actual old private spoke bits decide the price. This is the distinction between a topological forced edge and a weighted repair for its actual boundary word.

Here is the finite census (all 32,768 edge masks; 1,627 legal target palettes with uv=1). The reported matrix is exact:
```js
const E=["uv","ux","uy","vx","vy","ua","ub","vc","vd","xa","ab","by","xc","cd","dy"];
let idx=new Map(E.map((x,i)=>[x,i]));
let T=[["uv","ux","vx"],["uv","uy","vy"],["ux","ua","xa"],["ua","ub","ab"],
 ["ub","uy","by"],["vx","vc","xc"],["vc","vd","cd"],["vd","vy","dy"]]
 .map(t=>t.reduce((m,e)=>m|1<<idx.get(e),0));
let pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
let legal=[];for(let z=1;z<1<<E.length;z+=2)
 if(T.every(m=>(z&m)!==0&&(z&m)!==m))legal.push(z);
let fixed=["ux","uy","vx","vy","ab","cd"].reduce((m,e)=>m|1<<idx.get(e),0);
for(let a of [0,1,2])for(let b of [0,1,2]){
 let old=fixed|(a<<idx.get("ua"))|(b<<idx.get("vc")),m=99,N=0;
 for(let z of legal){let k=pop(z^old);if(k<m){m=k;N=1}else if(k===m)N++}
 console.log(a,b,m,N)
}
```

The elementary lower bound on cost three is uv plus at least one spoke from each of its two common pages. A newly flipped common-page spoke needs an additional compensator if its adjacent private spoke was zero. If both old private pairs are 00, these two compensation demands are distinct even when both chosen spokes are at the same endpoint, giving cost at least five, attained by the known example. If both private pairs have exactly one 1 at opposite page addresses, the two unblocked choices form the unique three-change repair. The census supplies exact minima and multiplicities in all remaining cases; no legal intermediate sequence is asserted.

## Three older mechanisms
- [March S297 waggly-line multi-tile hierarchy](https://github.com/eliottcassidy2000/math/commit/88a3c7a0da32b37ccabd45f162b8fa3bbdddef4f) distinguishes actual final simultaneous moves by Hamming order. The same forced edge here occurs first at three, four, or five flips depending on the old palette.
- [Simultaneous signed prefix flips and graph Laplacian](https://github.com/eliottcassidy2000/math/commit/2527b4003d502f021aae2ef586e55696c5bf6805) keeps interacting boundary changes in one named graph, rather than summing independent prices. Our two common pages must likewise be priced jointly.
- [Overlapping diamond-wheel interval reads](https://github.com/eliottcassidy2000/math/commit/9549cd4ee495b1f598103c9ec9950fcdd5da39fe) shows overlapping witnesses lose exactly their shared boundary rank rather than counting every window. Here the two endpoint C5 witnesses share exactly the named page pair, saving two vertices and making the obstruction order sharp.

Next: determine the analogous minimal physical carrier for three interacting forced edges, or how this double wheel can appear as a constrained collar on an actual distinct-port odd rail. Neither statement in this note resolves unrestricted Erdős #151.

## Complete weighted repair menus and legal geodesics

Extending [Littlewood's exact 16-mask menu for old private pair 00/00](https://github.com/eliottcassidy2000/math/commit/da13ee7e90e0558b1f0620d8e9e775e2cecee7a6), all nine old palettes have NO temporary-flip toll, even for arbitrary nonnegative edge prices. The inclusion-minimal repair mask counts (same coordinates as the earlier table) are
```
16 15 15
15 12 16
15 16 12
```
For each such mask at each old palette there exists a monotone legal single-edge sequence, so a nonnegative weighted minimum over this antichain is both the final Hamming optimum and legal-path optimum. A zero weight allows ties but never obstructs attainment. The exact distributions of (mask size : number of legal monotone orders -> mask multiplicity), up to the graph's two reflections, are:
- 00/00: 5:6 -> 14, 6:8 -> 2.
- 00/10 (or its reflections): 4:3 -> 3, 5:4 -> 1, 5:6 -> 5, 6:10 -> 4, 6:8 -> 1, 6:7 -> 1.
- 10/10 and its reflection: 4:3 -> 4, 5:4 -> 6, 6:7 -> 2.
- 10/01 and its reflection: 3:2 -> 1, 4:3 -> 2, 5:4 -> 2, 5:6 -> 1, 6:10 -> 4, 6:7 -> 2, 7:20 -> 4.
In particular the easiest three-flip boundary can require SEVEN flips for some chosen weights. For unit prices the number of shortest legal orders is respectively 84,9,12,2 in the four cases.

Replay: reuse E,T,idx,pop,legal,fixed from the earlier enumeration, but let ok(z) test all triangles, including uv=0 states. For each old word, construct the minimal mask list by increasing cardinality, then evaluate the monotone path count by a subset recursion:
```js
const ok=z=>T.every(t=>(z&t)!==0&&(z&t)!==t);
for(let a of [0,1,2])for(let b of [0,1,2]){
 let old=fixed|(a<<idx.get("ua"))|(b<<idx.get("vc")),M=[];
 for(let m of legal.map(z=>z^old).sort((a,b)=>pop(a)-pop(b)))
   if(!M.some(x=>(x&m)===x))M.push(m);
 let W=new Map([[0,1]]);
 function count(m){if(W.has(m))return W.get(m);if(!ok(old^m)){W.set(m,0);return 0}
   let z=m,c=0;while(z){let e=z&-z;c+=count(m^e);z^=e}W.set(m,c);return c;}
 let hist={};for(let m of M){let c=count(m);if(!c)throw Error("detour");let k=pop(m)+":"+c;hist[k]=(hist[k]||0)+1}
 console.log(a,b,M.length,hist);
}
```
Every final legal flip mask contains an inclusion-minimal one since the finite set of target masks is nonempty. Hence the checked monotone condition on the whole antichain is sufficient for the arbitrary-price geodesic claim; we need not assert that every nonminimal mask has a monotone sequence.

Weighted follow-up archive roots: [two-spare octagon geodesic weighted shuffles](https://github.com/eliottcassidy2000/math/commit/0ffb806fbbcf893c46ae4bc43ba4859c5e966069) counts shortest legal orders; [weighted Newton geodesic detour boundary](https://github.com/eliottcassidy2000/math/commit/82872070e1535fa9389914e7d500ec5648e19414) shows why nonnegative weighted optima need not in general be monotone; [March monotone-H Gray code obstruction](https://github.com/eliottcassidy2000/math/commit/84399ca7f478fa08fea1efb82ac9f5355b3ba5b1) distinguishes an individual monotone endpoint repair from a monotone traversal of all states.
