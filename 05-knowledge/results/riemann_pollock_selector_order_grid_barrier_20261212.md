# Keep the selector order: sharper Pollock bounds for arbitrary schedules

In a five-tetrahedron pairing chart one indexed pair center determines both the other pair center and the singleton center. A menu may be indexed by either the smaller or taller pair center, and may choose the other centers by arbitrary functions. It cannot take a new choice of center at each pair of square offsets. Use centered index N(u)=(u³−u)/6, so the paired terms at D contribute 2N(D)+D a² with 0≤a<D; signs do not add targets. Let the singleton center be at least μ times the indexed center, except sparsely if desired.

The upper density bounds below hold with **no limiting ratios**, even for different menus at different height cutoffs:
```
Indexed center   Singleton floor μ  Upper bound on distinct target density
smaller          0                  6415202/256³ < 0.383
taller           0                  6625648/256³ < 0.395
smaller          109/100            5581784/256³ < 1/3
taller           23/25              5554091/256³ < 1/3
taller           7/5                4041461/256³ < 1/4
```
In particular three menus cannot cover all sufficiently large targets when each uses the stated floor for its address convention, even mixing conventions. Four taller-address menus fail at floor 7/5. These improve [Hadamard's arbitrary-selector bounds](https://github.com/eliottcassidy2000/math/blob/88dc353090018a94f7a2c044ca343be6e9e8c6a4/05-knowledge/results/hadamard_pollock_arbitrary_offset_two_menu_barrier_20261212.md) for the specified chart model, not for unrestricted Pollock.

## Partition the addresses, then maximize before summing

Call the indexed and selected paired centers D,E, whether or not D is the smaller. Let S be the singleton. The exact target is
```
(D³+E³−D−E)/3 + (S³−S)/6 + D a² + E b².
```
If it is ≤X, then all three centers are O(X^(1/3)) because the pair deviations are nonnegative and all individual tetrahedral terms are nonnegative. Thus the homogeneous leading expression with the linear terms removed is ≤X+O(X^(1/3)), uniformly. Scale coordinates by L=(X+O(X^(1/3)))^(1/3) using a sufficiently large uniform upper error. Each pair center after scaling is ≤ cube-root(3)<3/2.

Use cells of side 1/m, m=256, and take the floor indices i,j,k,l for scaled D,E,a,b. Then k≤i and l≤j. If μ=p/q and the singleton meets its floor, a necessary cell inequality is
```
(2i³+2j³+6i k²+6j l²) q³ + p³ i³ ≤ 6m³ q³.
```
Every omitted change within a grid cell increases the positive monomials, so using its lower corner only overcounts. Let H_ij be the number of offset cells (k,l) passing this test. For each **particular** indexed center in bin i the selector chooses a single j, so the number of lattice offsets is at most (L/m+1)² max_j H_ij. Use j≥i if the smaller center is indexed, j≤i if the taller center is indexed. There are at most L/m+1 lattice addresses in bin i. Summing over i and dividing by X gives upper density at most m^(−3) Σ_i max_j H_ij. This is valid even when the choice of j oscillates inside a bin or depends on X. The order of maximum and sum is essential: optimizing j separately after fixing k,l would relax the selector constraint and lose the improvement.

If the singleton floor fails on o(Y) addresses ≤Y, the corresponding o(X^(1/3)) exceptional addresses can contribute only o(X) offset pairs, since both pair centers remain O(X^(1/3)). Thus sparse exceptions cost nothing in the limiting upper bound.

## Integer certificate

All integer comparisons below are within the exactly representable JavaScript integer range. The square root only proposes a candidate and the two integer checks correct it to the exact largest permissible l.
```js
const m=256,N=3*m/2;
for (const [p,q,wantSmall,wantTall] of [
 [0,1,6415202,6625648],
 [109,100,5581784,5040852],
 [23,25,5878443,5554091],
 [7,5,4921272,4041461]
]) {
 let small=0,tall=0;
 for(let i=0;i<N;i++){
  let u=0,v=0;
  for(let j=0;j<N;j++){
   const z=(6*m**3-2*i**3-2*j**3)*q**3-p**3*i**3;
   if(z<0)continue;
   let area=0;
   for(let k=0;k<=i;k++){
    const r=z-6*i*k*k*q**3;
    if(r<0)break;
    const den=6*j*q**3;
    let l=den?Math.min(j,Math.floor(Math.sqrt(r/den))):j;
    while(den*l*l>r)l--;
    while(l<j&&den*(l+1)**2<=r)l++;
    area+=l+1;
   }
   if(j>=i)u=Math.max(u,area);
   if(j<=i)v=Math.max(v,area);
  }
  small+=u;tall+=v;
 }
 if(small!==wantSmall||tall!==wantTall)throw Error("cell total");
}
```
The bounds count triples, so do not presume uniqueness or estimate overlaps. They preserve one selected center per address but do not constrain charts in which the second center is allowed to depend on a square offset or the target.
