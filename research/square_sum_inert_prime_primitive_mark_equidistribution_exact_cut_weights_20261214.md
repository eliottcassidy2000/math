# Exact physical residue-cut weights at inert primes dividing the center

Fix odd C>0 and an odd prime p|C with (2/p)=−1. In the ordered physical conflicts x²+y²−z²=2C, discard the jointly zero mark x=y=z=0 mod p. The remaining triples are **asymptotically uniform over the p²−1 nonzero isotropic triples modulo p**. This also holds within any fixed physical angular and height sector with positive limiting radial measure.

For C of p-valuation one there is no discarded mark. Thus maximizing over binary colors depending only on the root modulo p gives the exact limiting fractions below. In particular at p=11 the optimum is **11/15**, not merely the earlier 2/3 guarantee. These are residue-cut optima, not unrestricted physical MaxCut values.

| inert p | total unordered type weight | maximal crossing weight | exact fraction |
|---:|---:|---:|---:|
| 3 | 4 | 4 | 1 |
| 5 | 12 | 8 | 2/3 |
| 11 | 60 | 44 | 11/15 |
| 13 | 84 | 56 | 2/3 |
| 19 | 180 | 120 | 2/3 |
| 29 | 420 | 280 | 2/3 |
| 37 | 684 | 432 | 12/19 |

## 1. Uniformity inside each integral orbit

Use the [trace-zero matrix chart](https://github.com/eliottcassidy2000/abstract-structures/blob/0a74db7f59b01ae1c257dc97a60df31fb2fcffc5/abstract-concepts/square-sum-periodic-palette-conjugacy-lift.md)
```
T = [[y,x+z],[x−z,−y]], T²= D I, D=2C.
```
The integrality parity condition on off-diagonal entries is invariant under Γ(2) in SL₂(Z). There are finitely many Γ(2)-orbits of these integral matrices: their integral binary forms det(w,Tw) have fixed positive nonsquare discriminant 4D. Indefinite reduction gives finitely many primitive classes; nonprimitive contents divide a fixed discriminant, and going to Γ(2) has finite index.

Over the reals the adjoint orbit is the affine symmetric space of determinant −D, with stabilizer the real norm-one torus. Its stabilizer in Γ(2p) is a lattice in that torus: a nontrivial Pell matrix aI+bT with a²−Db²=1 belongs to it after taking a suitable power. The arithmetic orbit is discrete and closed, since it consists of integral points on the fixed quadric. Apply [Eskin–McMullen’s affine-symmetric-space counting theorem, Theorem 1.4](https://mathtube.org/sites/default/files/lecture-extra-files/mixing.pdf#page=4) to the finitely many Γ(2p)-suborbits. They have the same coefficient inside a given Γ(2)-orbit: they are conjugate by its lattice elements, Γ(2p) is normal, and such a conjugation preserves the invariant measure.

For the square cutoff, the region ∣x∣,∣y∣≤M is well-rounded on the real quadric. In projection the invariant volume is a constant times dx dy/|z| on each sign of z. Points on the ambient boundary shell of coordinate width O(εM) at ∣x∣=M or ∣y∣=M have total volume O(εM); small group moves displace coordinates by only O(εM) on the whole bounded region. Total volume is Θ(M). The same argument with angular and radial boundary strips, discarding initial radius ≤εM at volume O(εM), proves well-roundedness in fixed angular and height sectors. Coordinate-zero sets are negligible. This is consistent with the [unmarked radial law](https://github.com/eliottcassidy2000/math/blob/f816b761b24f883ce7f22115459dfe0af245911a/research/square_sum_actual_conflict_radial_density_all_tangents_20261214.md).

Γ(2) surjects onto SL₂(F_p) by upper and lower even shears. The set of Γ(2p)-suborbits mapping to any one residue in a given finite SL₂(F_p)-orbit has constant size by transitivity. Thus, within an integral orbit, every residue in its finite orbit has the same limiting weight in each physical sector.

## 2. A nonsquare symmetry balances the two nonzero orbits

Since p|D, every nonzero reduction is a nonzero nilpotent. These form two SL₂(F_p)-orbits, of equal size (p²−1)/2, interchanged by conjugation of nonsquare determinant. For example the determinant of every GL₂ centralizer element of a nonzero nilpotent is a square, while all nonzero nilpotents are GL₂-conjugate.

At an inert p, at least one of −1 and −2 is nonsquare. The matrices diag(1,−1) and [[1,1],[1,−1]] have those two determinants, respectively. Their geometric actions are sign changes, or interchange of x and y together with a sign change of z. In particular **each is a bijection of the integral triples in the full signed square window** (for the second one, the coordinate action is integral despite the matrix inverse's factor 1/2). The nonsquare choice interchanges the two finite orbits and proves that their total limiting masses are equal. As the integral-orbit constants multiply the same invariant real volume, the equality passes to the positive square and to each fixed sector. This last step needs the orbit-level counting, not just a claim that a reflection preserves the positive quadrant.

## 3. From uniform marks to exact cuts

Write m(a)=1 if a=0, 2 if a is a nonzero square, and 0 otherwise. The unordered type edge a≠b has weight proportional to
```
w(a,b)=m(a)m(b)m(a+b).
```
Here the common factor for converting ordered to unordered is immaterial. Same-type edges are absent outside the zero mark: for nonzero a the witness would have square 2a, impossible. Within each type, the individual residue roots form independent twins in this *weighted limiting graph*. The edge weight between any two individual residues depends only on their squares. With other colors held fixed, put all twins on whichever side is better; repeat type by type. Thus optimization over residues and over square types has the same exact value.

At p=11 the zero type has five incident edges of weight 4, and the nonzero types form a pentagon of weight-8 edges. Fix zero on the first side. If S is the set of opposite nonzero types, the score is 4|S|+8|δ_C5(S)|. Three vertices can cross four cycle edges, giving 44; no other cardinality does better. The other small values are the finite replay below.

The large-p upper order is also physical within this class. Relative to eight times the unweighted simple type graph, decrease the zero-star weights and the square-zero matching weights by four. The star correction has norm O(√p), the matching correction O(1), and the [Paley character estimate](https://github.com/eliottcassidy2000/math/blob/dd2df0bff4a57fc84baa65c8a86bc372e050f007/research/square_sum_inert_residue_cuts_paley_gram_square_root_gain_20261214.md) bounds the signed centered quadratic form by O(p^(3/2)). Since the total unordered weight is (p²−1)/2, the exact physical residue optimum at valuation one is 1/2+Θ(p^(−1/2)) as p varies over inert primes. The lower constant is furnished by the earlier Gram construction, which did not require any mark distribution.

If p²|C, the jointly zero mark is exactly the graph at C/p² scaled by p and has limiting fraction
```
ρ = κ_(C/p²)/(p κ_C)
```
by the radial law, where κ is its Euler mean. A cut using only mod p cannot cross these edges. Hence its exact limit is (1−ρ) times the table coefficient, or times the analogous weighted quotient optimum at larger p. A fixed maximizing residue map attains this limit; it need not be re-chosen for each M.

## Replay and archive transfers

```js
for(const p of [3,5,11,13,19,29,37]){
 const m=new Uint8Array(p);
 for(let x=0;x<p;x++)m[x*x%p]++;
 const X=[...m.keys()].filter(x=>m[x]), W=[];
 for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++){
  const a=X[i],b=X[j],w=m[a]*m[b]*m[(a+b)%p];
  if(w)W.push([i,j,w]);
 }
 let best=0;
 for(let s=0;s<2**(X.length-1);s++){
  let w=0; for(const [i,j,b] of W) if((((s<<1)>>i)^((s<<1)>>j))&1)w+=b;
  best=Math.max(w,best);
 }
 console.log(p,W.reduce((s,x)=>s+x[2],0),best);
}
```

- [Richelot Frobenius and Fano carriers](https://github.com/eliottcassidy2000/math/blob/164a376e74026390f875844ecdb02eeaf3111f62/05-knowledge/results/session97_overnight_arithmetic_carriers_20261029/supersingular/RICHELOT_FROBENIUS_AND_FANO.md): separate an orbit from the chosen read of its points; the last two finite orbits here must be balanced by a real symmetry.
- [Paley automata and Golay projections](https://github.com/eliottcassidy2000/math/blob/9a651bc8dcee2dfbccc83e863f405c8b443478d5/05-knowledge/results/paley_automata_orientation_trades_20261129/README.md): reversing a mark is extra information until the action exchanging the two sheets is available.
- [Ternary prism dual probes](https://github.com/eliottcassidy2000/math/blob/37bf966c29d8b9bdaff4aec6b396d631a40e42dc/05-knowledge/results/lagrange_tournament_gain_planar_dual_prism_20261212.md): keep the prism’s matching edges; in the physical quotient they carry half the weight of a strict nonzero square edge.
