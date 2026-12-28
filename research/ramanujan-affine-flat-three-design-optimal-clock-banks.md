# Exact near-multiple error banks from three-designs of minimum supports

## The theorem (fixed scalar integer-time banks)

Let C be a binary linear code of length N, minimum distance d>=3. Assume its minimum-support blocks contain a 3-(N,d,lambda) design with lambda>0 (the full set is allowed, including d=N). For positive integer a and e=0,1,2, with Delta=ad-e>0, the **least number of reports with distance at least Delta** in a multiplicity bank is
[
L_C(ad-e)=aN-e.
]
A report is one coordinate reading; different physical clock times of the same top-digit residue count separately. No adaptive error model is included.

*Upper bound*: give all coordinates weight a, except e distinct positions weight a-1. Every nonzero word has weighted support at least ad-e.

*Lower bound*: let w_i>=0 be integers and z_i=w_i-a, T=sum z_i. Every minimum-support block B has sum_{i in B} z_i>=-e. For e=0 average over all blocks, obtaining T>=0. For e=1 or 2, suppose T<-e. There is a pair with sum s<=-e: sort two smallest entries, z_1<=z_2. If s>=1-e, then z_2>=0 (integer), hence T>=s>=1-e, contradiction. Condition the design on the pair. Every other position appears in the same proportion (d-2)/(N-2), by the 3-design property. Therefore
[
-e\le s+\frac{d-2}{N-2}(T-s),\qquad
T\ge s+\frac{N-2}{d-2}(-e-s)\ge-e,
]
a contradiction. A single all-slot block when d=N is handled by exactly the same formula. This lower bound permits arbitrary oversampling, including weights far above a or zero.

The issue is a *three*-design conditional average; a two-design alone only supplies the unconditional average. This is a different mechanism from pricing tied pairs of parity-check columns.

## All binary Reed–Muller ranks, not only the nearest all-active rung

Take the binary digit cube F_2^m and the visible lower set of **all** monomials of degree <=m-r, 2<=r<=m. Thus C=RM(m-r,m), N=2^m and d=2^r. The minimum distance follows by induction on m: split f(x,y)=g(x)+y h(x). If h=0, both slices coincide and the bound doubles; if h!=0, the two slices have total support size at least wt(h), whose degree is <=m-r-1. Boundary cases degree zero or full degree are immediate. The product of m-r affine linear equations defining any affine r-flat is its indicator and has degree <=m-r, so all such flats are minimum supports. Any three distinct binary points are affinely independent; affine automorphisms are transitive on ordered distinct triples. Hence these flats form the required 3-design.

The exact optimal report counts are a2^m, a2^m-1, a2^m-2 at target distances a2^r, a2^r-1, a2^r-2 respectively. For r=2 this includes each distance 4a,4a-1,4a-2. In particular one error costs 2^m-1 and one erasure costs 2^m-2, whereas the single-clock tied-pair code has a different budget. For r>=3 this establishes infinitely many new distance targets beyond the one-error RM(m-2,m) special case.

The same bound is additive over a direct sum of such codes on disjoint coordinate fibers. Example: a lower set with degree <=k-2 in k designated bits, with all other bits unrestricted, has independent RM(k-2,k) restrictions on the 2^(m-k) fibers. The exact distance-three bank costs 2^m-2^(m-k), even though all parity-check digits may be active and repeated-column methods alone are insufficient.

## Scope in the divided-power register

In the scalar clock framework, Lucas maps visible binomial products to digit monomials and taking the top p-adic digit reduces report Hamming distance exactly to their binary evaluation code (provided all visible coefficients are arbitrary allowable multiples of their factorial valuations). This theorem applies when that digit lower set contains exactly the stated RM family, or the stated product family. It is not a claim that every factorial cutoff is of this shape. Choose distinct integer lifts for prescribed multiplicities. No actual Rule 30, Gilbreath or Collatz positive-orbit statement is inferred.

Adjacent frontiers: for an arbitrary lower set with no visible coatom, four-point supports are exactly indicators of affine planes with directions u,v whose nonzero minors u_i v_j+u_j v_i correspond to visible degree-(m-2) complements. Indeed expansion of the four delta polynomials gives these minors as the coatom-two coefficients; any lower coefficient with support on complement J can be nonzero only if the projection of the plane to J has rank two, thus contains a nonzero minor, and the downset then supplies it. Equivalently, the allowed graph of missing-coordinate pairs must contain all cross-edges of the nonzero column types (1,0),(0,1),(1,1). For an incomplete graph those plane supports need not be a 3-design; optimizing arbitrary such banks remains open here. For distances ad-3 the pair-average proof also fails: many deficit-one positions need not include a pair of deficit three.

## Exact replay

All nonzero words of RM(2,4), RM(1,4), RM(0,4), for a=1,2,3 and e=0,1,2: 18,711 weighted-distance checks. The exhibited weights attain the theoretical minima in every case. The full lower bound is analytic, not based on searching the capped multiplicity vectors.

```js
let N=16,m=4,checks=0;
for(let r=2;r<=m;r++){
  let d=1<<r, A=Array.from({length:N},(_,x)=>x)
    .filter(x=>x.toString(2).replace(/0/g,"").length<=m-r);
  let W=[0];
  for(let a of A){
    let mask=0;
    for(let x=0;x<N;x++)if((x&a)===a)mask|=1<<x;
    W=W.concat(W.map(w=>w^mask));
  }
  for(let a=1;a<=3;a++)for(let e=0;e<=2;e++){
    let min=Infinity;
    for(let w of W.slice(1)){
      let c=0;
      for(let x=0;x<N;x++)if(w&(1<<x))c+=a-(x<e?1:0);
      min=Math.min(min,c);checks++;
    }
    if(min!==a*d-e)throw Error("opt");
  }
}
console.log(checks);
```

## Provenance / typed archive links

- [Integer-time divided-power error codes](https://github.com/eliottcassidy2000/each-problem/commit/c5b54b451af1c251c59e61297ace56c76b9b3f72): exact top-digit reduction, initial tied-pair laws. [All single-clock rungs](https://github.com/eliottcassidy2000/each-problem/commit/e38f6e771f740a4cf223afe464e005b7c8d4e72a): repeat-factor compression. Our 3-design mechanism is independent of the shortening or quotient-check formula.
- [Physical Rule 90 Smith staircase](https://github.com/eliottcassidy2000/math/commit/76c817d17036beee5c064c1c1226713dc863d0e6): physical time and residue counts separate; integral count lattice there, weighted code support here.
- [Quadratic Pascal graph rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md): keeps the full binary graph of pair marks, not just the count. Here complementary monomial marks determine allowed four-point planes through minors; do not identify the two rank invariants.
- [Five-point deletion query certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-four-point-optimal-deletion-queries.md) and [exact vs noisy trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md): query availability is not recovery or arithmetic provenance. Affine-flat averaging supplies a closed lower certificate, not a prime-gap exclusion.
- Conversation exchange 1 (characters 0–5945) was read fully: alternating orientations and a three-position separation were offered as developmental interpretation, explicitly not an established law. The present code proof is a separate peer-triggered mathematical result, not empirical evidence for that interpretation.
