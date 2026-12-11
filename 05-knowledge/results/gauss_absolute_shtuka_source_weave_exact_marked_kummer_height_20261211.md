# Absolute-shtuka source weave: exact height of marked Kummer gluing

This is a test of what a definition must retain, not an absolute shtuka or a proof of the reported conjectures. The test compares **the least height of actual sections** while keeping every local Smith budget fixed.

## Which pieces transfer from the new sources?

- [Stuff: Adelic Descent](https://github.com/ascendnoosphere/Stuff/blob/main/Dec04/AdelicDescent.tex) separates rational, integral and restricted adelic Kummer systems. Its finite-level realization mechanism is Chinese remaindering on marked Mordell–Weil coordinates. The extension below asks for the exact cost of that finite realization, not just existence.
- [Davis/Astra: Drinfeld isogeny stabilization via trace duality](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/micheli-papikian-drinfeld-isogeny-stabilization/PROOF.md) uses the shortest vector in the actual dual norm lattice to bound the last isogeny minimum. This is a function-field argument with an ultrametric norm at infinity. In the arithmetic toy model below we can compute both a primal height cutoff and its marked dual obstruction. The exact function-field pairing is not assumed at a real place.
- [Stuff: Joint Smith Laws](https://github.com/ascendnoosphere/Stuff/blob/main/Dec10/JointSmithLaws.tex) keeps common-input kernel data beyond pair marginals. Here the local spectra retain neither the common coordinate direction nor its real size. [Algebra Jets](https://github.com/ascendnoosphere/Stuff/blob/main/Dec10/AlgebraJets.tex) gives a different reason to retain a first nonzero global read even when lower jets agree. Neither is used as a black-box height theorem.
- This complements [Hadamard's polarized rank-two control](hadamard_absolute_shtuka_polarized_local_gluing_height_gap_20261211.md), which separates shortest *homogeneous* sections in local-isomorphic lattices, and [the marked cut and Steinitz obstruction](kaczynski_absolute_shtuka_split_cut_steinitz_and_exact_frame_height_20261211.md). We instead price the **worst marked affine fiber**, in every rank, and compute a dual shortest vector exactly. [Scholze's Spec Z program](https://archive.mpim-bonn.mpg.de/id/eprint/4956/) and [Connes–Consani's arithmetic curve](https://arxiv.org/abs/2606.06604) are geometric targets for comparison, not identifications with this lattice.

## Exact gluing and an exact minimax height

Let Λ=Z^r with r≥2, fix N≥2 and an integer a≥1 with a^r≤N. Mark the basis vectors. For each p^e exactly dividing N, prescribe a residue of the linear coordinate
    b_a·x = x₀ + a x₁ + ⋯ + a^(r−1)x_(r−1)   (mod p^e).
The residue charts glue by CRT to a residue c mod N. Denote the kernel by L_(N,a). **Every local Smith tuple is the same for every a**: the map is onto with primitive first coefficient 1, and the local elementary factors of the kernel inclusion are (1,…,1,p^e). Away from N the full lattice remains. In particular the global kernel index is always N.

Let S=1+a+⋯+a^(r−1). The exact smallest integer radius R such that *every* compatible chart assignment has an integral section with ||x||∞≤R is
    R = ceil((N−1)/(2S)).
The image of that coordinate cube is contained in the integer interval [−RS,RS], so fewer than N positions cannot cover the quotient. At the displayed R, 2R≥a−1 because (a−1)S=a^r−1≤N−1. Adjacent choices of a leading digit have translates that overlap or touch: at digit a^j the lower-digit radius is R(1+⋯+a^(j−1)), so
    2R(1+⋯+a^(j−1))+1 ≥ a^j.
Induction fills the entire integer interval, not just its convex hull. It contains a complete residue system, proving equality. This is a literal signed-digit construction for sections, with the height cutoff separated from surjectivity.

There is a matching dual calculation. Under the standard trace pairing on the marked basis,
    L_(N,a)^∨ = Z^r + (1/N) b_a Z.
If a^r≤N/2, its **shortest sup norm is exactly a^(r−1)/N**. The generator gives the upper bound. For a nonintegral dual vector take its numerator k up to sign with 1≤k≤N/2. If k≥a^(r−1), the first coordinate already certifies the lower bound. Otherwise choose the largest j≤r−1 with a^j k≤N/2. If j=r−1 its centered coordinate is at least a^(r−1)/N. If j<r−1, maximality gives a^j k>N/(2a)≥a^(r−1). The integral dual vectors have length at least one. Thus the dual detects the large direction in which section height accumulates, even though the unmarked local Smith factors cannot see it.

For a fixed rank and fixed positive definite quadratic height, the sharp worst-case height is comparable to R². Varying a with N realizes every growth scale from N^(2/r) to N², with all local Smith tuples still identical, even fixing N at each stage. Indeed given 1/r≤θ≤1 choose a comparable to N^((1−θ)/(r−1)) with a^r≤N/2 (constant a=1 at θ=1). Then R≍_r N^θ. All constants may be taken uniformly across the family for a fixed height form.

## Kummer and polarized interpretations, with the marks kept visible

On a fixed free rank-r Mordell–Weil summand of an abelian variety, mark a basis P₀,…,P_(r−1) and use \(P(x)=\sum_j x_j P_j\). Kummer injectivity identifies its finite reductions with subgroups of the marked Kummer images (take the summand in the full Mordell–Weil decomposition). A linear projection of these marked coordinates is exactly the preceding test. The canonical height on the free lattice is a positive definite quadratic form, so it gives the stated range of height exponents on actual points. The chosen projection is a **marked** observable; it need not be canonical under a change of basis.

In rank two one can carry the same local polarization along the comparison. Replace the plus sign in the coordinate functional by minus (this does not change either sup-norm formula) and restrict to a=s² with s coprime to N. Compare L_(N,1) with L_(N,s²). At primes dividing N the diagonal map diag(s,s⁻¹) carries one lattice to the other and preserves (xy′−x′y)/N; away from N both equal the standard local lattice. The maps also commute with the two diagonal operators diag(Q,1), diag(1,Q) whenever Q≡1 mod N, so stability and the alternating adjoint identity can be held fixed. Yet the affine gluing radius changes from ceil((N−1)/4) to ceil((N−1)/(2(1+s²))). For N=3^M, take admissible s coprime to 3 of order N^(1/4); the worst quadratic heights change by a factor of order N. This extends the polarized homogeneous example in the precise direction needed by a global-section estimate: the height of an *inhomogeneous* overlap witness.

## A deliberately small design constraint

An arithmetic transport package should keep the actual comparison functional in the shared rational frame, the integral kernel and paired dual, and the real height form used to select sections. Replacing these by elementary divisors, separate local isomorphism classes, or a scalar determinant bill is inadequate even in the marked rank-one quotient test. Conversely we do not need to store arbitrary presentation matrices here: the common coefficient vector and the height suffice to reconstruct the budget. For a fixed increasing compatible family, a uniform height cap forces a genuine global marked section by the finiteness of the bounded-height candidate set and the nested-intersection argument. The missing step for absolute shtukas is a **canonical geometric construction and estimate supplying that cap**, not another finite CRT witness.

Directions now separated in the source map: the height penalty above is different from [the class-group obstruction to a marked integral frame](kaczynski_absolute_shtuka_split_cut_steinitz_and_exact_frame_height_20261211.md) and from [the transport invisible to all single-cycle Smith probes](shannon_integral_shtuka_gluing_same_cycle_words_different_sections_20261211.md). A useful next stress test is to insert the same paired cutoff into a comparison surviving tensor product and ramified Frobenius, rather than change the metric independently in each chart.

Replay: 2,980 exact quotient-covering checks and 2,219 exact dual shortest-vector checks.

```js
const assert=require("node:assert/strict");
const mod=(x,N)=>(x%N+N)%N;
let covers=0,duals=0;
for(let N=2;N<=160;N++)for(let r=2;r<=7;r++)for(let a=1;a**r<=N;a++){
 const b=Array.from({length:r},(_,i)=>a**i),S=b.reduce((x,y)=>x+y,0),R=Math.ceil((N-1)/(2*S));
 function reachable(R){
  if(R<0)return 0;let Q=new Set([0]);for(const t of b){const P=new Set;for(const q of Q)for(let x=-R;x<=R;x++)P.add(mod(q+x*t,N));Q=P;}return Q.size;
 }
 assert.equal(reachable(R),N);assert.ok(reachable(R-1)<N);covers++;
 if(a**r<=N/2){
  let shortest=N;
  for(let k=1;k<N;k++){const nums=b.map(x=>mod(k*x,N));shortest=Math.min(shortest,Math.max(...nums.map(x=>Math.min(x,N-x))));}
  assert.equal(shortest,a**(r-1));duals++;
 }
}
console.log({covers,duals});
```
