# The tetrahedron needs five distinct loop bits to protect one triangle sign

This is a different precise 3-to-5 transition suggested by the [graded tetrahedron](https://github.com/eliottcassidy2000/math/blob/f4f1133ff859e5e3057b8a4169b17e9a953f49cc/05-knowledge/results/four_vertex_3_to_5_graded_tetrahedron_20261208/README.md), the [Paley face atlas](https://github.com/eliottcassidy2000/math/blob/f4f1133ff859e5e3057b8a4169b17e9a953f49cc/05-knowledge/results/cauchy_psl23_tournament_tetrahedra_golay_torsion_moore_20261212.md), and the one-error Collatz merger read problem. The new quantity is the number of **distinct physical loop reports needed to decide a named triangular sign**, not to reconstruct the sign chart.

## What the Moore transition actually gives

Fix a root in a diameter-two Moore graph of degree k. Its k neighbors have disjoint sets of k−1 other neighbors (otherwise there is a triangle or square), exhausting the remaining vertices. Between each two such branches the leaf edges form a perfect matching: each leaf in one branch must reach the other branch's root neighbor within two steps, and cannot have two neighbors in that branch without making a square. This gives a labelled permutation on each branch-pair seam. Relabelling leaves in a branch changes incident matching charts, but a product around a loop changes only by conjugation.

For k=2 there are two one-leaf branches, hence one closing edge, giving C5. For k=3 there are three two-leaf branches, with support the triangle K3. Gauge two seam matches to the identity. To avoid a triangle of leaves, the third seam must be the transposition. The leaf graph is then a single 6-cycle (rather than two triangles), giving the rooted Petersen completion. Four branch ports, by contrast, carry the tetrahedral support K4. K4 is a **diagram of branch pairs**, not itself a diameter-two Moore graph. At more than two leaves per branch one can read the sign of each matching, but sign does not detect a fixed point of the holonomy: the identity and the 3-cycle on three leaves both have even sign and differ on fixed points. For 56 leaves the identity and a product of two 28-cycles give the same distinction. No Moore existence conclusion follows from the signed probe alone.

## Exact five on the tetrahedron

Keep only signs, as bits. The three independent fundamental loop bits of K4, obtained using a star spanning tree, are a,b,c, with a the named triangular sign. Query each simple circuit at most once and allow at most one wrong answer. The four triangles and three quadrilaterals give exactly the seven nonzero linear functionals:
    
    a, b, c, a+b+c, a+b, a+c, b+c.

This is the binary simplex report set, with one linear relation among the four faces. The goal is only to decide a correctly, for arbitrary b,c.

**Five fixed reports suffice:** a,b,a+b,c,a+c. Take the majority of a, b+(a+b), and c+(a+c). The three reconstructions use disjoint physical reports. Four fixed reports cannot work: consider the four chart differences with a=1. Each functional other than a distinguishes exactly two of these four, and a distinguishes all four. With four reports there are at most 4+3·2=10 incidences, below the twelve needed for cross-class distance at least three. That distance condition is necessary and sufficient to correct one wrong report for the decision.

**Feedback does not beat five in the worst case.** The exact minimax replay below permits queries to depend on all answers and forbids reuse; it checks all seven actions whenever legal. It represents separately charts consistent with zero errors and with exactly one. A branch is terminal once all surviving charts give the same named bit; empty branches are likewise terminal. The recurrence exhausts every possible next read and reply, so verifies the adaptive lower bound without assuming a linear decision rule.

```js
const masks = Array.from({length:8}, (_,q) => {
  let m=0;
  for(let x=0;x<8;x++){
    const z=x&q, bit=(z^(z>>1)^(z>>2))&1;
    m |= bit << x;
  }
  return m;
});
const memo=new Map();
function cost(zero,one,used){
  const all=zero|one;
  if(!(all&0x55)||!(all&0xaa)) return 0;
  const key=[zero,one,used].join(",");
  if(memo.has(key))return memo.get(key);
  let best=99;
  for(let q=1;q<8;q++) if(!(used&(1<<q))){
    const yes=masks[q],no=255^yes, uu=used|(1<<q);
    best=Math.min(best,1+Math.max(
      cost(zero&yes,(one&yes)|(zero&no),uu),
      cost(zero&no,(one&no)|(zero&yes),uu)));
  }
  memo.set(key,best); return best;
}
if(cost(255,0,0)!==5)throw Error("unexpected adaptive cost");
```

This is a sharp reading distinction. A lone triangle gives only one physical loop functional, so **three independent copies** of its bit would correct one lie, but reading its three separate seams once would not do so: one edge can change the parity. The tetrahedron buys a real five-read no-reread replacement, by turning one local predicate into three disjoint witnesses. This differs from the separate 3-to-5 tournament path restriction and from the Collatz 3G-to-2G feedback saving across independently hidden bands. Here the nuisance chart is shared and feedback does not lower the worst-case price. For the full chart instead of one named triangle, a fixed bank needs six distinct reports: puncture simplex once for distance three; any two omitted reports co-occur in the support of a nonzero word of weight four, leaving distance at most two.
