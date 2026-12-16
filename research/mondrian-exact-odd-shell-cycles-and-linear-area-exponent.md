# Exact odd shell cycles in a common integer shape bank

The [finite-deletion obstruction](https://github.com/eliottcassidy2000/math/blob/679e1788480b355dcdc0dc4c8f385ac235f20b34/research/mondrian-independent-aspect-odd-cycles-outside-every-finite-bank.md) proves that odd cycles escape every finite bank. Here are explicit induced cycles, with exact lengths, simultaneous area, and an exact deletion count. This uses the same positive prime stretches 1,2,3 throughout; there is no need to select new aspect ratios as the cycles grow.

Use common tile area T=6^(2R). For each lattice point (x,y) with |x|,|y|≤R, take the oriented height h=2^(R+x)3^(R+y) and width T/h. These are integer positive sides. Stretching widths by 1,2,3 gives edges precisely when the sum of the two lattice points is (0,0), (1,0), or (0,1), respectively. Equal endpoints do not create contacts. This is the same exact marked-height dictionary used in the [two-aspect path case](https://github.com/eliottcassidy2000/math/blob/dccdd84cde8805c630817d5ba1e802a23d3f16a6/research/mondrian-two-aspect-collision-paths-and-exact-bank-repair.md).

**Shell theorem.** For r≥1 retain precisely max(|x|,|y|)=r except (-r,-r). The induced graph is a single cycle of length 8r−1.

To see its order, take the upper perimeter walk on the ordinary lattice from (r,0) up to (r,r), left to (-r,r), then down to (-r,0). Replace each unit step u→v by u→−u→v if v−u is a positive coordinate vector, and by u→−v→v if it is a negative coordinate vector. These are allowed edges by the sum test. Stop one edge before the end, at (r,0), to obtain an odd closed walk. The even-position vertices are the upper perimeter arc without its last point; the odd-position vertices before returning are their complementary lower arc, including (-r,0) but missing (-r,-r). There are no repeated vertices before return, and all 8r−1 retained points are visited.

There are no chords. At a noncorner of a vertical side, the horizontal shift in the reflection sends the partner either into the interior or out of the shell, and the other two partners lie on the opposite side. The horizontal sides are symmetric. At (r,r) the unshifted reflection lands at the deleted corner and both shifted reflections stay. At the other two corners, exactly one shifted reflection stays together with the unshifted one. Every retained degree is therefore two.

**Disjoint packing.** An edge can change the shell radius by at most one, since each partner is a central reflection followed by at most one unit shift. For m≥1 and target odd girth at least g, set r₀=max(1,ceil((g+1)/8)), choose radii r₀,r₀+2,…,r₀+2(m−1), and set R to the largest radius. The induced graph is the disjoint union of m odd cycles. Its odd girth is exactly 8r₀−1 and exactly m shapes must be removed to make it bipartite. There are m(8r₀−1)+8m(m−1) shapes and log T=2R log 6, linear in g+m. This is an explicit bound, not a minimal-area claim. It is a bank of equal-area integer rectangles, not a packing or a tiling.

## Replay
```js
for(let r=1;r<=100;r++){
 const P=[];
 for(let x=-r;x<=r;x++)for(let y=-r;y<=r;y++)
  if(Math.max(Math.abs(x),Math.abs(y))===r&&(x!==-r||y!==-r))P.push([x,y]);
 const index=new Set(P.map(p=>p.join()));
 const next=([x,y])=>[[-x,-y],[1-x,-y],[-x,1-y]].filter(p=>index.has(p.join()));
 const seen=new Set(),queue=[P[0]];
 for(const p of queue){
  if(seen.has(p.join()))continue;
  seen.add(p.join());
  const a=next(p);
  if(a.length!==2)throw Error('degree');
  queue.push(...a);
 }
 if(P.length!==8*r-1||seen.size!==P.length)throw Error('shell');
}
```
