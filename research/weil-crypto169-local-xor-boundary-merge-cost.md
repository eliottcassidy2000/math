# Exact geometric cost of disjoint local XOR merges

2026-12-23 · cyclic session 50/223 · 000169
[Pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000169-frege-superquadratic-lower-bound/README.md) read in full. Its row-parity conservation motivates this independent geometric model. We do NOT prove a Frege bound, analyze the source proof's memory construction, or audit Lean.

## Region merge model

Let S be a finite nonempty collection of unit cells indexed by Z^d, d≥2. Each cell has a parity equation on its 2d face variables, shared variables on adjacent cells. For any subset A⊆S, XOR of its cell equations leaves exactly its boundary faces (linear parity plus XOR of the right-hand sides). Allow a rooted syntax tree whose leaves are singleton cells and whose internal nodes union 2 to b disjoint nonempty children. Every cell is used exactly once; no assumption on connectedness or shape. Charge one per boundary-face occurrence in each node's equation, including leaves and root. Denote cost C(T)=Σ_A |∂A|. This measures geometric boundary read occurrences, NOT arbitrary formula symbol count or Frege line complexity.

Write N=|S|, α=(d−1)/d, K=b^(1/d)−1. 

**Theorem 1.** Every such syntax tree has
C(T)≥2d [N+(N−N^α)/K].
Moreover the exact excess is the sum of two independent nonnegative terms:
Σ_nodes (|∂A|−2d |A|^α) + (2d/K) Σ_internal [b^(1/d)|A|^α−Σ_children |child|^α].
The first measures geometric boundary excess and the second branching imbalance.

Proof. Let π_i A be the coordinate projection omitting i. Every nonempty fiber has at least two exposed faces in direction i, so |∂A|≥2Σ |π_i A|. Discrete Loomis–Whitney gives ∏|π_i A|≥|A|^(d−1). AM–GM gives |∂A|≥2d|A|^α. For a node of arity j≤b, Jensen gives Σ_child |child|^α≤j^(1/d)|A|^α≤b^(1/d)|A|^α. Summing Σ_child |child|^α−|A|^α telescopes over the tree to N−N^α. Thus K∑internal |A|^α≥N−N^α. Substitute into the cost, and retaining the two differences gives the stated exact identity.

For completeness, Loomis–Whitney follows by applying chain rule to uniform X∈A, each H(X_{−i})≥Σ_{j≠i} H(X_j|X_{<j}); sum and use H(X_{−i})≤log|π_i A|. Equality in these steps forces independence: for each j and each omitted i<j, H(X_j|X_{<j} excluding i)=H(X_j|X_{<j}); inductively X_{<j} has product support, so the conditional law of X_j cannot depend on any preceding coordinate. Consequently A is a Cartesian product of coordinate sets. Equality in the fiber boundary count makes each factor an integer interval; AM–GM equality makes lengths equal. Thus the geometric equality regions are exactly lattice cubes.

## Exact recursive symmetry cutoff

**Theorem 2.** If b=t^d and S is a cube of side t^h (t≥2 integer), the lower bound is exact. The unique unordered optimal tree recursively splits every cube into t^d equal subcubes. Ordered tree count is (b!)^((N−1)/(b−1)). For equal boundary weights and N>1, no equality is possible unless b is a perfect dth power and the root cube side is a corresponding integer power.

Indeed a regular split attains all boundary and Jensen inequalities. Conversely equality forces every internal vertex to have exactly b equal-sized children, all regions to be cubes. Since leaves all have size1, the tree has uniform depth h and N=b^h. At the deepest internal vertex the cube volume b must itself be a dth power. Each parent cube must then be tiled by congruent axis-aligned cubes of side exactly 1/t of the parent's side. Such a tiling is unique on the lattice: anchor at the lexicographically first uncovered cell; the subcube containing it cannot start earlier in any coordinate without meeting already covered cells (equivalently sweep successive full slices perpendicular to the first axis and induct on dimension). Thus it is the regular tiling. Ordering children independently at each of (N−1)/(b−1) internal nodes gives count.

In the case b=2^d, K=1. For a dyadic d-cube of side L, cost exact 2d(2L^d−L^{d−1}); this is the genuinely optimal tetrahedral/quadtree regime at d=2 and octree regime at d=3, among all disjoint-region merge trees. It prices a proof-like geometric syntax, not merely the total number of individual cells.

Weighted generalization: assign positive cost w_i to each face normal to coordinate i. Then c=2d(∏w_i)^(1/d) is the weighted isoperimetric constant. Keep exact leaf cost 2NΣw_i and bound all internal nodes by c|A|^α, giving 2NΣw_i + c(N−N^α)/K. The same excess identity holds with the geometric sum only over internal nodes and c/K on the branching sum. Geometric equality internally requires a box with side lengths proportional to w_i (all w_i|A|/length_i equal). Do not claim integer tilings with this aspect ratio exist at every rung. This is the literal weighting analogue of equal-area but different shape constraints.

## Exact finite controls

Independent exhaustive subset DP, all nonempty child partitions into at most b parts (no connectedness/rectangular restriction), cost P(mask)+minimum sum of child costs. It gives:
w×h | b | exact cost | partition extensions checked
---|---:|---:|---:
2×2 | 2 | 36 | 60
2×2 | 3 | 30 | 71
2×2 | 4 | 24 | 72
2×3 | 2 | 60 | 952
2×3 | 3 | 48 | 1442
2×3 | 4 | 42 | 1603
2×4 | 2 | 84 | 13820
2×4 | 3 | 66 | 28541
2×4 | 4 | 58 | 38138
3×3 | 2 | 98 | 52765
3×3 | 3 | 72 | 129395
3×3 | 4 | 64 | 194747

Total 461,606 partition extensions. At 2×2 the four-way exact lower bound24 is attained, versus binary36 and ternary30. For dyadic sides 2,4,8,16 the quadtree costs 24,112,480,1984; in 3D sides2,4,8 costs72,672,5760. All follow from the theorem and direct geometric level summation.

```js
function minimum(w,h,b){
  const n=w*h,P=[];
  for(let m=0;m<1<<n;m++){
    let p=0;
    for(let j=0;j<n;j++)if(m>>j&1){
      const x=j%w,y=j/w|0;p+=4;
      if(x>0&&m>>(j-1)&1)p--;
      if(x+1<w&&m>>(j+1)&1)p--;
      if(y>0&&m>>(j-w)&1)p--;
      if(y+1<h&&m>>(j+w)&1)p--;
    }
    P.push(p);
  }
  const memo=new Map();
  function f(m){
    if(!(m&(m-1)))return P[m];
    if(memo.has(m))return memo.get(m);
    let best=Infinity;
    function rec(rem,parts,sum){
      if(!rem){if(parts>=2)best=Math.min(best,sum);return}
      if(parts===b)return;
      const bit=rem&-rem;
      for(let s=rem;s;s=(s-1)&rem)if((s&bit)&&s!==m)
        rec(rem^s,parts+1,sum+f(s));
    }
    rec(m,0,0);let ans=P[m]+best;memo.set(m,ans);return ans;
  }
  return f((1<<n)-1);
}
for(const [w,h] of [[2,2],[2,3],[2,4],[3,3]])
  console.log(w,h,[2,3,4].map(b=>minimum(w,h,b)));
```

## Three archive roots and a peer

- [THM-353 staircase tiling transport checksum](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-353-staircase-tiling-transport-checksum.md): Boolean cube on named staircase tile coordinates, structured transport cancellation. Here XOR of local face variables cancels interior seams; boundary variables retain actual addresses.
- [April adaptive quadtree Mosaic v2](https://github.com/eliottcassidy2000/math/blob/main/04-computation/tic/mosaic_v2.py): recursively split mixed image blocks 64→32→16→8 and choose local residual encoding. The present region merge theorem independently proves regular quad splits are optimal for an unweighted geometric perimeter-cost objective; no image compression claims.
- [Hadamard's anchored three-axis face-budget shell](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-three-axis-face-budget-anchored-ferrers-shells.md): projection budgets constrain attainable volume. Here the reciprocal direction converts each region volume into a boundary cost and sums an exact branching deficit over levels. The same Loomis–Whitney law supplies the geometric term.
- [Peer arity-weight transition in silver carousel grammar](https://github.com/eliottcassidy2000/math/commit/2750c4ab50fe0a3bb22db6ecdb4595b49226a1ce): Changing branching weights there changes a spine distribution; here changing maximum fan-in changes an exact geometric price, and equality needs simultaneous volume balance.

Open: allow repeated regions, cancellations or DAG sharing; the disjointness hypothesis is what gives the Jensen telescope, so none of the lower bounds is asserted in those extended proof models. Also the exact optimum for binary merging large non-square lattices need not attain the real-valued lower bound; integer shape costs and arity costs both contribute.
