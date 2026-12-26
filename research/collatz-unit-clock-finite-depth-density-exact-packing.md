# Exact finite-depth density over unit-clock periodic macro trees

2026-12-26. The [large-guard tail](https://github.com/eliottcassidy2000/each-problem/commit/73e8c09c9d3122cb97bb5d6e262fda914d10023a) permits arbitrary transient macro durations; the [packed leaf tradeoff](https://github.com/eliottcassidy2000/math/commit/d091f267c59aff7beaeca9949cae37b72b610034) keeps every transient clock one. Here is an exact finite-density optimizer in the latter subclass, for every odd modulus, dyadic precision and height cap.

Fix M=2^a m, m odd divisible by3, 1≤d≤H≤a+1. Consider any periodic coloring satisfying f(T^{r(f(n))}n)=F(f(n)), with every transient clock one, root clock unrestricted, and maximum macro depth at most H. Let D^unit_(a,d,H)(m) be the largest density of colors of depth ≥d over such trees (not a prescribed tree).

For each doubling orbit O on multiples of3 modulo m, length ℓ, write ℓ=q(H+1)+r with 0≤r≤H. Then exactly

    D^unit_(a,d,H)(m) =
      [2^(1−d)/m] Σ_O [q(H−d+1)+max(r−d,0)].                (1)

For d>H or H=0 this density is zero. If 3∤m all periodic colors are constant. The formula differs from the arbitrary-macro-clock packing at a minimal dyadic guard, because the last transient cannot skip root phases when its clock is fixed to one.

## 1. Upper bound from high-lane runs

The all-periodic classification guarantees the unique fixed root and depth≤a+1. The high-lane lemma in the packed-leaf theorem says: any odd phase b with high dyadic class colored root is root across its entire dyadic fiber. Each nonunit doubling orbit contains such a root phase; all 3-units are root.

Read the high-lane labels along actual successive E steps (halving on odd residues). A transient high phase of depth j>0 must have successor of depth j−1: choose a positive lift of sufficiently high valuation to remain on that lane after one physical even step. Thus each circular orbit splits into root phases followed by runs of high transient phases of lengths l_i≤H, with depths l_i,l_i−1,...,1 in the halving direction. Empty runs between adjacent roots are allowed.

If any color at phase b has depth ≥d, then its high-lane depth must also be ≥d: otherwise after the shorter high-lane unit path it reaches a full-root phase, while the actual low-lane macro path still has a transient label (the first d−1 steps are forced even). Moreover such a low-lane input must have v2(n)≥d−1. Consequently each high phase of depth ≥d contributes at most 2^(1−d)/m density. The number of such phases in a run of length l_i is (l_i−d+1)_+.

Include one root phase per run, giving costs c_i=l_i+1∈[1,H+1] and sum c_i=ℓ. The objective is Σ(c_i−d)_+. Convexity (or transferring one unit from a smaller nonzero block to a larger block until full, merging when possible) maximizes it by filling as many blocks of cost H+1 as possible, then one leftover block of cost r>0. To make this precise: for u≤v≤H+1, if u+v≤H+1 merge the pair, as (u+v−d)_+≥(u−d)_++(v−d)_+; otherwise replace it by costs H+1 and u+v−(H+1), which are at least as spread and preserve the sum, so convexity gives no loss. Repeating on pairs of non-full costs leaves at most one non-full block. Thus the orbit maximum is q(H−d+1)+max(r−d,0), proving the bound.

## 2. Simultaneous attainment of all depth tails at fixed H

On each odd orbit, choose the maximizing partition (full blocks of H transients and one root, remainder one root and r−1 transients). Let K(b) be the displayed high-lane depth, zero on root phases. Globally give root B the lcm of the odd orbit lengths as macro clock. For a positive integer n with odd phase b define

    D(n)=min(K(b), v2(n)+1).

If D=0 assign B; if D>0 assign the color (b,D), retaining only realized pairs. This is periodic modulo M since K≤H≤a+1. Every transient has clock one. If D≥2, n is even and the successor has high depth K−1 and valuation v2(n)−1; hence (b,D) maps exactly to (E b,D−1). If D=1, either K=1 and an even step reaches a root phase, or valuation zero and the odd step reaches a 3-unit. Root phases stay root after the common root-clock run: if any odd step occurs it is a unit, otherwise the odd phase returns to itself. Hence this is a finite rooted tree of actual color depth D(n). For every d≤H, phase b with K(b)≥d gives all residues of valuation ≥d−1, attaining the per-phase bound exactly. The *same partition* maximizes all d simultaneously, so (1) is not merely separate marginal optima.

## 3. Comparison

For minimal guard a=d−1 and H=d, the orbit contribution is floor(ℓ/(d+1)), compared with floor((ℓ−1)/d) when even the final transient clock may jump directly to the reserved root. For fixed H and a≥H−1 additional dyadic bits do not improve this unit-clock density optimum, though [packed leaves](https://github.com/eliottcassidy2000/math/commit/d091f267c59aff7beaeca9949cae37b72b610034) can exploit them to realize more named leaves at a given odd phase count. The objective distinction is essential.

In the limit a→∞ with H=a+1, (1) approaches for each fixed ℓ (ℓ−d)_+, and the limiting unit-clock optimum is 2^(1−d)/m Σ_O (ℓ−d)_+. Arbitrary clocks can jump over the root phase and revisit allowed phases, producing the different limiting law in the [large-guard theorem](https://github.com/eliottcassidy2000/each-problem/commit/73e8c09c9d3122cb97bb5d6e262fda914d10023a). No equality of the two models is claimed.

## 4. Independent finite packing replay

For ℓ up to12, H up to6 and every d≤H, enumerate all nonempty circular root masks, keeping one marked root at the first phase; compute every run and objective. These 252 (ℓ,H,d) exact maxima agree with the formula.

```js
let checks=0;
for(let l=1;l<=12;l++)for(let H=1;H<=6;H++)for(let d=1;d<=H;d++){
 let best=0;
 for(let mask=1;mask<(1<<l);mask++){
  if(!(mask&1))continue;
  let run=0,max=0,value=0;
  for(let i=1;i<=l;i++){
   if(i===l||(mask>>i&1)){
    max=Math.max(max,run);value+=Math.max(0,run-d+1);run=0
   }else run++
  }
  if(max<=H)best=Math.max(best,value)
 }
 let q=Math.floor(l/(H+1)),r=l%(H+1);
 if(best!==q*(H-d+1)+Math.max(0,r-d))throw Error("packing");
 checks++
}
console.log(checks)
```

Archive links: [named cycle cut protection](https://github.com/eliottcassidy2000/math/commit/6b8dcc03a789ad44d3a268d70829347ff956ed87), [literal wrap packing](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-thirty-wrap-literal-banks-minimal-slope-packing.md), [orbit covering](https://github.com/eliottcassidy2000/math/commit/41e5f8f818c11b768be7b38b8f44444c1b06fef6). This optimizer keeps actual consecutive high-lane slots and does not treat a graph label as a phase. Ordinary Collatz remains open.