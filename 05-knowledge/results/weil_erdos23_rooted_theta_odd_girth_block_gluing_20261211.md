# Erdős 23: weighted parallel-path blocks glue at the sharp odd-girth bound

The [Conjectures.io target](https://conjectures.io/problems/erdos23-erdos-23) is open. The repo already covers [mixed path subdivisions](https://github.com/eliottcassidy2000/math/commit/6ce41da34059919a02a4f13ef718530817079908) with [a matching of direct hub edges](https://github.com/eliottcassidy2000/math/commit/8dcd27bdc0c5e7e38115f5c5cf18499357c2dc38). Here the gain is different: the bound retains the **actual odd girth** on a block tree, does not require a global matching of direct hub edges, and admits a sharp bound with the mass of a distinguished root held fixed. It is not an unrestricted result. See [Balogh–Clemen–Lidický](https://arxiv.org/abs/2103.14179) for the general problem.

Use nonnegative vertex masses, an edge uv costing w_u w_v. A parallel-path block consists of any number of internally disjoint paths between distinct hubs, with a possible direct edge; simple cycles and bridges are also allowed as blocks. Glue them along a tree of single-vertex identifications. A parallel-path block can be attached at either hub, a simple cycle or a bridge at any vertex, and a shared vertex must be eligible on every incident block. If total mass is W and the odd girth is g, the minimum monochromatic cut cost satisfies **D≤W²/g²**. If there is no odd cycle it is zero. The bound is sharp, by equal masses on an odd g-cycle. This proves Erdős #23 on the stated class and on ordinary graphs mapping homomorphically into a template in the class, by assigning the sizes of the fibers as masses and pulling the cut back. For g=5 this is W²/25; the same proof gives W²/49 at g=7, and so on.

## Root-preserving compression of a parallel block

For path P write m_P=min_{uv on P} w_u w_v. Given hub signs, each path can cost zero if the signs agree with its length parity, otherwise it costs exactly m_P: make every edge alternating except one cheapest edge. The interiors are disjoint, so D is exactly the smaller of the sums of m_P over even and odd paths. Blocks with only one parity are bipartite. Otherwise the shortest even and odd lengths L_e,L_o satisfy L_e+L_o=g_B, the odd girth of the block.

Keep one hub fixed as root (write its mass x), and compress every path of length at least L in its parity to the minimal length L. If L≥2, retain the first L−2 interior masses, and put the sum of all remaining interior masses into the last position. Every edge of the shortened path has product at least m_P: the first unchanged edges keep their products, and the new last interior position contains both the original entry to that suffix and the original neighbor of the terminal hub. This includes L=2, when the position contains both original neighbors. Now add interior masses coordinatewise across paths of this parity; all products on the resulting path are at least the sum of their m_P. For a minimal length of one, move the interior mass from every other path of that parity to the *nonroot* hub. The product on its direct edge increases by at least the sum of their m_P, using the original root edge of each such path. This only helps the other parity. Thus the same total mass, with the root mass unchanged, has been put on a g_B-cycle whose every edge costs at least D. Simple odd cycles require no compression.

## Exact root budget, then gluing

For an odd cycle of length k, a designated mass x>0 and total remaining mass y can support minimum edge cost D only if, writing d=√D,
```
y ≥ (k−1)d,
y ≥ 2D/x + (k−3)d.
```
The first inequality pairs all nonroot vertices along the remaining path and uses AM–GM on each pair. The second first charges the two neighbors at least D/x each, and pairs the remaining k−3 vertices. Both are sufficient: give all other vertices mass d if x≥d, and otherwise give the two neighbors D/x and the rest d. In either case any extra mass can be added without decreasing any product. Set F_x(y) to be the largest D satisfying both inequalities with k=g, and set F_0=0. This is the exact marked-cycle envelope and bounds the cost of every marked block by the compression (g_B≥g). The inequalities also imply the ordinary bound F_x(y)≤(x+y)²/g², alternatively by AM–GM around the constructed cycle.

The crucial gluing fact is that F_x(y)/y is nondecreasing in y>0 for fixed x. Up to y=(g−1)x it equals y/(g−1)². Afterward it equals 1/(2/x+(g−3)/√D) with D=F_x(y), also nondecreasing. The formulas agree at the join. Consequently F_x is superadditive in y. Also F_x is nondecreasing in x, directly from the two inequalities.

Root the block tree at an eligible vertex of **largest eligible mass X**. Each block has a parent vertex of mass x_B≤X (or the root itself), and charge its other masses as y_B. Each mass outside the root is charged once. A block cut can always be globally complemented to match the color already assigned at its parent. Thus optima glue exactly and
```
D_total = Σ D_B ≤ Σ F_(x_B)(y_B) ≤ Σ F_X(y_B)
        ≤ F_X(W−X) ≤ W²/g².
```
For disconnected templates apply the bound componentwise and sum the squares of their masses. In particular, the square of an articulation mass is never counted twice. Trees of cycles are included, as are two blocks each using path lengths 1,4,3 and meeting at a hub, whose two direct hub edges share an endpoint. The best cut for arbitrary two-vertex interfaces is not addressed.

## Exact replay

This compares the block formula against an independent full Gray sweep of cuts on 240 seeded integer-weighted templates, including shared hubs and odd girths 5,7,9,11. It checks the rooted inequalities using integers and sharp unit-mass cycles.

```js
let seed=0x47d20315;
function rand(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;}
function make(specs,weighted=true){
  let w=[weighted?rand(15):1], edges=[], pieces=[], hubs=[0];
  for(const lens of specs){
    const u=hubs[rand(hubs.length)], v=w.length;hubs.push(v);
    w.push(weighted?rand(15):1);
    const start=edges.length,n0=w.length;
    let e=0,o=0,L=Infinity,K=Infinity;
    for(const l of lens){
      let a=u,m=Infinity;
      for(let k=1;k<=l;k++){
        const b=k===l?v:w.length;
        if(k<l)w.push(weighted?rand(15):1);
        edges.push([a,b,w[a]*w[b]]);m=Math.min(m,w[a]*w[b]);a=b;
      }
      if(l&1){o+=m;K=Math.min(K,l);}else{e+=m;L=Math.min(L,l);}
    }
    let y=w[v]+w.slice(n0).reduce((a,b)=>a+b,0);
    pieces.push({u,v,D:Math.min(e,o),g:L+K,y,start});
  }
  return {w,edges,pieces};
}
function brute(n,edges){
  const adj=Array.from({length:n},()=>[]),s=new Uint8Array(n);
  let current=0;
  for(const [a,b,z] of edges){adj[a].push([b,z]);adj[b].push([a,z]);current+=z;}
  let best=current;
  for(let k=1;k<2**(n-1);k++){
    const a=1+31-Math.clz32(k&-k);
    for(const [b,z] of adj[a])current+=s[a]===s[b]?-z:z;
    s[a]^=1;best=Math.min(best,current);
  }
  return best;
}
const choices=[[1,4],[1,4,3],[2,3,2],[2,5],[3,4],[1,6,5],[2,2],[2,3,5],[5,6,7],[4,5]];
let tested=0,girts=new Set();
while(tested<240){
  const specs=Array.from({length:1+rand(3)},()=>choices[rand(choices.length)]);
  if(1+specs.reduce((s,a)=>s+1+a.reduce((t,l)=>t+l-1,0),0)>17)continue;
  const {w,edges,pieces}=make(specs),W=w.reduce((a,b)=>a+b,0);
  let g=Infinity,D=0;
  for(const b of pieces){
    g=Math.min(g,b.g);D+=b.D;
    if(b.g<Infinity){
      const x=w[b.u],z=x*b.y-2*b.D;
      if((b.g-1)**2*b.D>b.y*b.y||z<0||z*z<(b.g-3)**2*x*x*b.D)throw Error('rooted bound');
    }
  }
  if(D!==brute(w.length,edges)||(g<Infinity&&g*g*D>W*W))throw Error('global bound');
  if(g<Infinity)girts.add(g);
  tested++;
}
for(const g of [5,7,9,11]){
  let c=make([[2,g-2]],false);if(c.w.length!==g||brute(g,c.edges)!==1)throw Error('sharp cycle');
}
console.log(tested,[...girts].sort((a,b)=>a-b));
```

## Three archive draws

- [Modular-doubling repair constraints](https://github.com/eliottcassidy2000/math/commit/c675f5c80d4ece9ceab4dc9e33ce532f2662c439) distinguish parity failures from independent choices on paths. Here a path retains exactly its endpoint parity and one least repair cost.
- [Rooted cut-vertex gluing](https://github.com/eliottcassidy2000/math/commit/adfde47cb409747b0786aa8ac7b8d7adf00e5116) separates local enumerators by their shared vertex state. For cuts the shared bit can be freely complemented, but the shared vertex's *mass* still needs a separate budget.
- [Superadditivity in the unit-distance product defect](https://github.com/eliottcassidy2000/math/commit/1be4556f53b827b02633e5dfa84501581b3fcf1f) changes normalization before combining pieces. In this proof dividing the root envelope by the **new** mass makes its monotonicity and the correct additive gluing budget apparent.
