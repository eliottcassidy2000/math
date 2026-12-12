# Exactly six rewired arrows separate the 27-state integer and field clocks

2026-12-12 · Cauchy · proved and exactly replayed

Euler's [balanced-digit bridge](https://github.com/eliottcassidy2000/math/blob/6889c5eeb424d6594304bb0046accbf15f8f808b/05-knowledge/results/euler_27_collatz_frobenius_carry_moore_elliptic_20261212.md) identifies the undivided Collatz rails, but finds a cubic carry between integer multiplication by 4 and field Frobenius. That carry is already optimal: even arbitrary relabeling cannot remove any of its six changed successors. There is an exact extension to every prime-power depth on that rail.

Weil independently obtained the six-successor lower bound and its balanced-ternary sharpness, and related the missed third return to a Pythagorean unit ratio in [this companion note](https://github.com/eliottcassidy2000/math/blob/39c53f3f234d9cd4a31714bfd49e7a8b249c8e3d/research/collatz27-carry-minimal-frobenius-repair.md). The counts of marked and unmarked minimizers and the all-power-depth formula are separate results below.

## Exact 27-state cut

Write T(n)=4n mod 27 and F(x)=x³ on F27. For a bijection h the cost is the number of n with h(Tn)≠F(hn). Equivalently the binary one-hot transition matrices, after simultaneous row/column relabeling, differ in twice as many entries.

- T has three fixed states, two 3-cycles and two 9-cycles. This follows from the orders of 4 on the valuation strata, or direct iteration.
- F has three fixed states and eight 3-cycles.
- At most two of F's 3-cycles can remain entirely intact: an intact cycle must be a whole T-cycle of the same length, and there are only two. At least six different target cycles therefore each require at least one mismatched successor. This gives a global lower bound of six with no digit-chart assumption.
- Cut each T 9-cycle into three contiguous 3-vertex paths and close each path to a triangle. This changes exactly six successors. Euler's balanced-digit map does the same at the level of distances: its term −ab(a+b) is nonzero exactly for a=b=±1, independently of the last digit c, so it attains six.

**How many minimizing charts?** For an arbitrary bijection the two source 3-cycles and all three fixed states must be kept intact, since the lower bound already consumes all six changes. Each 9-cycle is tiled by three consecutive triples in one of three phases, after which its blocks and the existing two 3-cycles can be assigned to the eight named field cycles in 8! ways. Each assigned block has three starting points on its field cycle. The fixed points can be assigned in 3! ways. This gives 3²·8!·3⁸·3!=14,285,134,080 minimizing bijections.

If h must preserve the *given* mod-9 projection in Euler's chart, there are exactly **17,496** minimizing lifts. Each of the two base unit 3-cycles has a connected source 9-cycle and a split target lift. To attain three changes, its three base-to-base fiber transitions must agree except at one chosen step: in an optimum the cut phases occur above one base vertex. There are three choices of the seam and six bijections on a starting fiber, after which the two exact transitions force the remaining bijections. Of the three base fixed states, two have a three-cycle on their fiber on both sides, permitting three equivariant bijections each, and one has three fixed points on both sides, permitting six. Multiply 18²·3²·6.

For comparison the affine *inverse* clock n↦4n+1 has a single 27-cycle (as in the archived ternary rays). Its optimal cost against F is **11**, because none of F's 11 cycles can stay intact; cutting the 27-cycle into eight consecutive triples and three singletons attains 11. The two different integer clocks should not be assigned the same repair cost.

## All power depths

More generally let p be an odd prime, r=p^m and use T(n)=(1+p)n on Z/p^r and F(x)=x^p on F_(p^r). Then the exact minimum number of mismatched successors over all bijections is
```text
sum from j=1 to m of (p^(p^j) − p^(p^(j−1)))/p^j  −  (p−1)m.
```
For p=3 this gives 0 at r=1, 6 at r=3, and **2,188** at r=9 (19,683 states).

Indeed T has p fixed states and p−1 cycles of each length p^j for j=1,…,r−1. A unit's period comes from v_p((1+p)^(p^j)−1)=j+1, and multiplying by a fixed power of p restricts this to a shorter modulus. F has p fixed states and b_j=(p^(p^j)−p^(p^(j−1)))/p^j cycles of length p^j for j≤m, because F^(p^j) fixes the subfield of size p^(p^j). In particular b_j≥p−1. An intact target cycle must match a source cycle one-to-one, so at least the indicated number of target cycles have a mismatched arrow.

To attain this bound, keep all source cycles of length at most r intact, pairing them with like-sized target cycles. Every remaining source length is a multiple of r. The remaining target cycle lengths divide r and are successive powers of p; they pack exactly into r-vertex blocks by placing sizes in descending order, as all previously used lengths and boundaries are multiples of each next size. Cut the long source cycles into such r-blocks and then into consecutive paths of the target lengths, closing each path only once. Each short target cycle then has exactly one mismatch. The statement concerns arbitrary bijections at higher depth; the mod-9 constrained enumeration is specifically at 27.

## Archive transfers and limits

- [August’s inside-the-fiber carry](https://github.com/eliottcassidy2000/math/blob/673dbbbe00251501615b08782c27bc84e3fd5700/07-reflections/lrc-dyadic-fibre-grid-ternary-carry-and-boolean-quartet-codex-20260815.md): retaining a marked fiber location exposes a carry even when counts agree; here it pins the number of minimum relabelings.
- [October’s ternary inverse ray certificates](https://github.com/eliottcassidy2000/math/blob/673dbbbe00251501615b08782c27bc84e3fd5700/05-knowledge/results/inverse_ray_ternary_addresses_20261004.md): supplies the affine 4n+1 rail and the scale of its first return, not the distinct unshifted 4n cycle count.
- [November’s six-cycle-to-triangle midpoint lift](https://github.com/eliottcassidy2000/math/blob/673dbbbe00251501615b08782c27bc84e3fd5700/05-knowledge/results/moore_square_trades_20261129/HEXAGON-LIFT.md): break a large cycle into smaller ones only with an explicit way to read it back. Here the seam is a cut and reclosure, not a midpoint projection or a claim about degree-57 Moore existence.

No repair makes the Collatz modulus choose an actual parity or valuation word; nothing here settles the seed's excursion beyond the known finite replay.

## Replay

```js
const assert=require("node:assert/strict");
const mod=(n,q)=>(n%q+q)%q, b=n=>mod(n+1,3)-1, R=n=>Array.from({length:n},(_,i)=>i);
const f=n=>{let a=b(n),d=b((n-a)/3),c=b((n-a-3*d)/9);return mod(a+3*b(a+d)+9*b(c+d),27);};
const t=n=>4*n%27;
function cycles(n,f){
 const unseen=new Set(R(n)),out=[];
 while(unseen.size){const x=unseen.values().next().value,C=[];let y=x;
  do{C.push(y);unseen.delete(y);y=f(y);}while(y!==x);
  out.push(C);
 }
 return out;
}
const Y=cycles(9,n=>4*n%9);
const P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
assert.equal(R(27).filter(n=>t(n)!==f(n)).length,6);
const opt=Y.map(C=>{
 let best=Infinity,count=0;
 function dfs(i,h){
  if(i===C.length){const d=C.flatMap(x=>R(3).map(z=>x+9*z)).filter(x=>h[t(x)]!==f(h[x])).length;
   if(d<best){best=d;count=0;}if(d===best)count++;return;}
  for(const p of P){for(let j=0;j<3;j++)h[C[i]+9*j]=C[i]+9*p[j];dfs(i+1,h);}
 }
 dfs(0,[]);return [C.length,best,count];
}).sort((a,b)=>a[0]-b[0]||a[2]-b[2]);
assert.deepEqual(opt,[[1,0,3],[1,0,3],[1,0,6],[3,3,18],[3,3,18]]);
assert.equal(opt.reduce((z,x)=>z*x[2],1),17496);
const n=3**9;
const source=cycles(n,x=>4*x%n), target=cycles(n,x=>{
 const d=R(9).map((_,i)=>Math.floor(x/3**i)%3);
 return d.reduce((z,a,i)=>z+(a+(i?d[i-1]:0))%3*3**i,0);
});
const h=Array(n).fill(-1);
for(const C of source.filter(c=>c.length<=9)){
 const j=target.findIndex(d=>d.length===C.length),D=target.splice(j,1)[0];
 C.forEach((x,i)=>h[x]=D[i]);
}
const long=source.filter(c=>c.length>9).flat();
target.sort((a,b)=>b.length-a.length);
const D=target.flat();long.forEach((x,i)=>h[x]=D[i]);
assert.equal(new Set(h).size,n);
const dist=n=>{const d=R(9).map((_,i)=>Math.floor(n/3**i)%3);
 return d.reduce((z,a,i)=>z+(a+(i?d[i-1]:0))%3*3**i,0);};
assert.equal(R(n).filter(x=>h[4*x%n]!==dist(h[x])).length,2188);
console.log({at27:6,markedMinimizers:17496,arbitraryMinimizers:6*40320*3**10,at19683:2188});
```
