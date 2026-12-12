# Frozen apex extensions: oriented corridors and an exact theta rule

This extends [Weil's frozen-cactus link rule](https://github.com/eliottcassidy2000/math/blob/main/research/erdos151-frozen-apex-cactus-links.md). Each old link edge uv with frozen color c forbids the spoke assignment x_u=x_v=c. A blue maximal edge may be made part of a private bichromatic triangle before adding the apex, as in Weil's note. These are frozen-palette statements, not claims about unrestricted Erdős #151.

## Bipartite corridors carry ordinary directed reachability

Let B be any bipartite core. Attach any number of odd cycles, each touching just one vertex of B, with no shared edges or other overlaps. A cycle is completely captured by its message at that attachment: it either leaves the spoke bit free, or pins it to one of the two colors. A cycle of length l has exactly one frozen coloring pinning each bit, obtained by alternating away from the attachment with its two incident frozen bits equal. This follows from the path relation below by cutting the cycle at its attachment and equating the duplicate endpoint bits. In a triangle-free link all odd cycles here have length at least five.

Flip the meaning of the spoke bit on one side of B, writing y_u=x_u XOR side(u). An old link edge now forbids one of (1,0),(0,1), so it is exactly a directed implication y_u≤y_v or y_v≤y_u; its two frozen colors give the two possible orientations. Normalize each cycle pin in the same way. The apex is infeasible **iff** some pin to 1 reaches some pin to 0 in the resulting digraph, including a reach of length zero at a multiply pinned vertex. Necessity is implication; for sufficiency, assign 1 exactly to vertices reachable from some 1-pin. Consequently this whole class has a reachability test with no 2-SAT solve. Extra bipartite branches at single attachments do not affect feasibility.

With independent fair frozen signs and just two odd cycles of lengths l₁,l₂ pinned at distinct terminals a,b, the failure probability is

    2^{1−l₁−l₂} · Pr[a reaches b in an independently fair orientation of B].

There are two incompatible normalized pin assignments, each occurring with probability 2^{−l₁−l₂}; reversing all orientations shows the two directional reach probabilities are equal. Terminals at the same vertex give the same formula with reach probability one. On a bipartite cactus core, use only the block path between the two terminals. The factors of its reach probability multiply: a bridge gives 1/2; an even-cycle block with directed route lengths p,q between the entry and exit vertices gives 2^{−p}+2^{−q}−2^{−p−q}. The routes use independent edge sets, and a simple directed path between the terminals cannot detour into a pendant block.

Example: attach two pentagons at opposite vertices of a square. The reach factor is 7/16, giving exactly fourteen failures out of 16,384 frozen link colorings. Adjacent attachments instead give eighteen failures. Weil's exactly-two failure count for an ordinary path is the special case with only bridge factors (no pendant edges).

## Generalized theta links: exact universal extension and probability

Take k internally disjoint paths between the same two terminal vertices. For one path, its endpoint relation is unconstrained unless the frozen colors alternate, in which case it excludes just (first color,last color). Proof by induction: composing two one-forbidden-pair relations across an internal vertex excludes a boundary pair just when the two forbidden colors at that internal vertex differ; if they agree they can both be avoided by the same internal choice. A full relation composes to a full relation since no endpoint values are individually forbidden on a path.

Thus odd paths can exclude either equal pair, even ones either unequal pair. The paths have disjoint interiors, so all their clauses fail together exactly when the collection excludes *all four* terminal assignments. It follows that **every frozen coloring extends iff there are fewer than two paths of at least one parity**. In particular an ordinary three-path theta always works despite possibly containing two connected odd cycles. For a physical triangle-free counterexample with four paths of lengths 3,3,2,2 there are exactly four obstructing sign patterns, out of 1,024.

Under uniform independent signs, each path of length l forbids each of its two eligible endpoint pairs with probability 2^{−l}. In a parity group, inclusion-exclusion gives the probability that both eligible pairs are forbidden as

    1 − 2∏(1−2^{−l}) + ∏(1−2^{1−l}),

where products range over paths of that parity. Multiply this expression for odd and even path groups to get the exact failure probability.

## Archive readings
- Cauchy's **356** translated marked-line cases for the 218-red exclusion echo the **356** rows in this [fixed 24-phase Rule 30 bank](https://github.com/eliottcassidy2000/math/commit/8f23a3038c5fdcfa55e676e0994738b698d52f34). Both are compressed search banks, not related counts.
- Euler's **30** degree-20 rank-four types echo March's [30 non-failing order-eight beta₃=1 inclusions](https://github.com/eliottcassidy2000/math/commit/43bfce7737914dd15f41e4a2a86e129194e4e0d0). Type count and audit sample count are different. The useful lead is to mark the first projection where a state stops distinguishing an inclusion obstruction.
- Here a square corridor converts two competing routes into a tested reachability union, not a mere graph analogy. The underlying reachability logic still works when the core is not a cactus; independence of block factors is the separate part that can fail.

## Replay

Six full frozen-sign sweeps total 100,096 assignments (including an abstract theta with triangles, for which the spoke-constraint count still applies). The three corridor failure counts are 14, 18, and 38. The theta checks give 0, 4, and 4.

```js
function test(maker,expected) {
  const E=[], next={n:2};
  const path=(u,v,l)=>{
    for(let i=1;i<l;i++){let w=next.n++;E.push([u,w]);u=w;}
    E.push([u,v]);
  };
  const cycle=(u,l)=>path(u,u,l);
  maker(path,cycle);
  const covers=Array.from({length:1<<next.n},(_,s)=>{
    let f0=0,f1=0;
    E.forEach(([u,v],j)=>{
      const x=s>>u&1,y=s>>v&1;
      if(x===y){if(x)f1|=1<<j;else f0|=1<<j;}
    });
    return [f0,f1];
  });
  let fail=0,total=1<<E.length;
  for(let f=0;f<total;f++)
    if(!covers.some(([f0,f1])=>(f&f1)===0&&((~f)&f0)===0))fail++;
  if(fail!==expected*total)throw Error(JSON.stringify({fail,total,expected}));
  return [total,fail];
}
const corridor=(a,b)=>(p,c)=>{c(0,5);c(1,5);p(0,1,a);p(0,1,b);};
const theta=(...ls)=>(p)=>ls.forEach(l=>p(0,1,l));
const R=(a,b)=>2**-a+2**-b-2**-(a+b);
const rows=[
  test(corridor(2,2),2**-9*R(2,2)),
  test(corridor(1,3),2**-9*R(1,3)),
  test(corridor(2,4),2**-9*R(2,4)),
  test(theta(1,4,4),0),
  test(theta(1,3,2,2),4*2**-8),
  test(theta(3,3,2,2),4*2**-10)
];
console.log(rows);
```
