# The critical factorial covers have an exact whole-guard loss and hole-topology law

[Shannon's critical-wheel theorem](https://github.com/eliottcassidy2000/math/blob/3976441fe20e8874c483f2f66614af68ec9b3a28/research/shannon-riesel-nested-wheel-exact-max-factorial-covers.md) says that with odd prime axis q, dyadic depth a≤5, exactly q mixed guards and at least one mixed full-order guard, every complete cover has a unique uncovered dyadic row h, and mixed guards label the odd columns bijectively. This gives 2^a q! marked full covers. It also forces a whole-guard-erasure law independent of which permutation of the columns is chosen.

Write the mixed orders as 2^{b_j}q, 0≤b_j≤a, j=1,…,q. Their dyadic parts are exactly the subtrees of depth b_j containing h. The i-th dyadic guard (order 2^i) is the sibling subtree at depth i along the path to h; it contains 2^{a−i} dyadic rows. Its intersection with mixed guard j is the entire sibling subtree in that odd column if b_j<i, and empty otherwise.

It follows that every full cover has multiplicity at most 2 and exactly
[
C_2=\sum_j(2^{a-b_j}-1)
]
double-covered cells. Erasing any one mixed prime opens **one** cell, on the hole row. Erasing dyadic guard i opens exactly
[
L_i=2^{a-i}s_i,\qquad s_i=q-\#\{j:b_j<i\}.
]
In particular no full critical wheel is fault-tolerant to even one arbitrary whole-guard erasure. This is a loss theorem for the complete-cover class, not an assertion that all partial covers have these losses.

Using the [archived exact order multiplicities](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/wheels_spine14_shield_20261116/WHEELS2.md):
```
q  period  double-covered cells  lost cells by dyadic order
3    24            8              8,4,1
5    80           26              32,12,4,1
7   112           29              48,20,6,2
```
Each of the q mixed erasures loses exactly one cell in every case. The total exclusive masses are 16,54,83, equal to period minus C₂. For q=5 and q=7, the maximum single lost-guard area grows sharply, despite the factorial growth in number of ordinary covers.

## The missing cells have a closed topology spectrum

On the bit-reversed dyadic axis, each sibling subtree is an interval; keep the odd axis cyclic. After deleting dyadic guard i the holes are that interval times the s_i odd columns whose mixed clocks do not reach it. Each of the subsets of s_i columns occurs equally often across the q! phase permutations. For 0<s<q, the number of s-subsets of a cyclic q-set with exactly r runs (connected components in the cycle graph) is
[
\frac{q}{r}\binom{s-1}{r-1}\binom{q-s-1}{r-1}.
]
Proof: choose a distinguished run-start (q choices), compose s into r positive run lengths and q−s into r positive gap lengths, then divide by the r possible distinguished starts of the same subset. Thus the whole-erasure hole has exactly r connected components in the CRT cylinder, with that multiplicity (times s!(q−s)! for labeled phase choices at fixed h). If s=0 there are no components; if s=q there is one.

The new 3→5→7 phenomenon is literal:
- At q=3 every single dyadic deletion leaves one connected hole.
- At q=5 the orders 4 and 8 each leave a hole with either one or two components, in five subsets each.
- At q=7 the order-8 deletion leaves three odd columns; its possible component counts 1,2,3 occur in 7,21,7 subsets respectively. The counts sum to 35. Order-4 and order-16 deletions each have component counts 1,2 in 7,14 subsets.

Thus the number of potential connected defect components grows from 1 to 2 to 3 at the critical prime sequence 3,5,7, while the dyadic tree itself remains nested. The topology is the adjacency geometry of the actual deleted-guard hole, not the reachability topology of an arbitrarily chosen tournament. The odd-column permutation becomes a placement of hole components once the named seam is retained.

## Replay

```js
function choose(n,k){if(k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return v;}
const cases=[{q:3,a:3,b:[0,2,3]},{q:5,a:4,b:[0,1,2,3,4]},{q:7,a:4,b:[0,1,2,2,3,4,4]}];
let D=[],losses=[];
for(const x of cases){
 D.push(x.b.reduce((s,b)=>s+2**(x.a-b)-1,0));let loss=[];
 for(let i=1;i<=x.a;i++){
  let s=x.q-x.b.filter(b=>b<i).length;loss.push(2**(x.a-i)*s);
  let h={};for(let m=1;m<1<<x.q;m++)if(m.toString(2).replaceAll("0","").length===s){
   let r=0;for(let j=0;j<x.q;j++)if((m>>j&1)&&!(m>>((j+x.q-1)%x.q)&1))r++;
   h[r]=(h[r]??0)+1;
  }
  for(let r=1;r<=Math.min(s,x.q-s);r++)if(h[r]!==x.q/r*choose(s-1,r-1)*choose(x.q-s-1,r-1))throw Error("runs");
 }
 losses.push(loss);
}
if(String(D)!=="8,26,29"||JSON.stringify(losses)!=="[[8,4,1],[32,12,4,1],[48,20,6,2]]")throw Error("loss");
```

This combines the archived nested dyadic wheel, the marked [rectangularization model](https://github.com/eliottcassidy2000/math/blob/a0fb4d148a15505e5493f8735ef5792247a71caf/research/riesel-24-crt-rectangularizations-torus-slicing.md), and the Gilbreath double-hit erasure idea. It gives exact topology and fault costs for the factorial covers, not a claim about Riesel minimality, all primes q, or the unrelated Platonic and Moore classifications.
