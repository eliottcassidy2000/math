# Exact octahedral repairs exist, but two affine axes cannot supply them

The [minimal local repair](https://github.com/eliottcassidy2000/math/blob/04645da93797ef9c008937e9b16bf793fd563277/research/shannon-pollock-octahedral-minimal-index-sum-repair.md) for target 5m³ keeps the quartet mean at m and reserves m−s,m+d,m+s, with d=0 when 4|m and d=2 otherwise, s=1 or 3. The local repair does yield actual sums of seven distinct positive octahedral numbers, but a fixed bank of simple affine charts cannot make this a universal construction.

## Exact first repaired roots and finite counts

For 4≤m≤1200, exactly 163 roots have a distinct positive representation in one of the two prescribed charts. The count drops to 85 if we require actual nonzero displacement d=2. All three nonzero root classes mod 4 have examples:

| m mod 4 | first m | s | seven indices | total roots through 1200 |
|---:|---:|---:|---|---:|
|0|52|1|33,51,52,53,57,58,60|78|
|1|117|1|94,95,116,118,119,137,142|31|
|2|50|1|42,44,49,50,51,52,64|30|
|3|227|3|161,209,224,229,230,262,276|24|

Within these 163 roots, s=1 alone works at 90, s=3 alone at 65, and both work at eight. Among the four mod-27 classes obstructed in the pinned s=1 chart with 4|m, the first exact repaired case is m=136 with s=3, indices (103,118,133,136,139,149,174). There are nine such roots through 1200. These counts are scope-specific, not lower bounds for the number of all seven-term representations and not a claim that the other roots fail Pollock.

## No indefinitely working polynomial indices with affine symmetric anchors

Let A,B,C be the FCC coordinates and take a fixed integer d, allowing s to depend on m. Exact equality is

    6m(A²+B²+C²)+6ABC
      = m³−6dm²−(7+6d²+12s²)m−d(2d²+1).

Suppose all four flexible positive indices and the symmetric anchor radius s were polynomial functions of the root m, valid on infinitely many positive m. Positivity of every octahedral summand and the total 5m³ bound each index by O(m), so their polynomials are affine; the same holds for s. Write (A,B,C)=αm+β and s=um+v. Complementary pair sums give |α_i|≤2. The cubic coefficient identity is

    6(||α||²+α₁α₂α₃) = 1−12u².

For each i the two transverse terms α_j²+α_k²+α_i α_j α_k are nonnegative when |α_i|≤2. Hence each |α_i|≤1/√6. The coefficient of m on the left is

    6(||β||² + α₁β₂β₃ + α₂β₁β₃ + α₃β₁β₂)
       ≥ 6(1−1/√6)||β||² ≥0,

using ∑_{i<j}|β_iβ_j|≤||β||². But the right coefficient is −(7+6d²+12v²)<0. Contradiction. This works even for real polynomial coefficients on the positive branch, and contrasts with the [pinned tetrahedral affine obstruction](https://github.com/eliottcassidy2000/math/blob/aed63613885b111f7f3f5e61c6a727fbdaa311b8/research/hadamard-pollock-pinned-affine-five-adic-obstruction.md), which uses a different prime gate.

If d≠0, in fact **two fixed rational affine axes** A=αm+β and B=γm+η suffice to force finiteness when s is from a fixed finite list of affine formulas. Choose an integer K clearing the four denominators. Modulo m the equation gives

    6(Kβ)(Kη) C ≡ −K² d(2d²+1)  (mod m).

If the coefficient of C vanishes, only finitely many m divide the nonzero constant. Otherwise C=(jm−K²d(2d²+1))/(6(Kβ)(Kη)) where j is an integer from a bounded interval, because |C|<2m. Thus a single affine C and a single affine s would apply infinitely often if the original family did. That contradicts the coefficient proof. One affine axis, or genuinely nonlinear moving anchors, are not excluded.

## Replay

At a positive packet all |A|,|B|,|C|<2m by complementary pair sums. For fixed A, B²+C²+(A/m)BC is nonnegative. Cyclically all three coordinates have magnitude at most √(H/m), where H is the required value of mQ+ABC. The exact integer replay uses this bound, tetrahedral symmetry (A≥B≥|C| with A,B nonnegative), and the quadratic in C. It explores every candidate without assuming positivity of a point solely from its congruences.

```js
function scan(N){
 const O=x=>x*(2*x*x+1)/3, out={}, maps={};
 for(let m=4;m<=N;m++){
  const d=m%4?2:0;
  for(let s of [1,3]){
   const H=(5*m**3-4*O(m)-O(m-s)-O(m+d)-O(m+s))/2;
   if(H<0)continue;
   const bound=Math.floor(Math.sqrt(H/m));let witness=null;
   for(let A=0;A<=bound&&!witness;A++)for(let B=0;B<=A&&!witness;B++){
    const DD=(A*B)**2+4*m*(H-m*(A*A+B*B));if(DD<0)continue;
    const z=Math.round(Math.sqrt(DD));if(z*z!==DD)continue;
    for(let C of [(-A*B-z)/(2*m),(-A*B+z)/(2*m)]){
     if(!Number.isInteger(C)||Math.abs(C)>B||((A+B+C)&1))continue;
     const x=[m+(A+B+C)/2,m+(A-B-C)/2,m+(-A+B-C)/2,m+(-A-B+C)/2,m-s,m+d,m+s];
     if(new Set(x).size!==7||x.some(v=>v<=0)||x.reduce((a,b)=>a+O(b),0)!==5*m**3)continue;
     witness=x.sort((a,b)=>a-b);break;
    }
   }
   if(witness){(out[m]??={})[s]=witness;}
  }
 }
 return out;
}
const h=scan(1200),n=[0,0,0,0],types=[0,0,0];let b=0;
for(const [m,x] of Object.entries(h)){
 n[m%4]++;
 types[x[1]?(x[3]?2:0):1]++;
 if(m%4===0&&[1,8,19,26].includes(m%27))b++;
}
if(n.join()!=="78,31,30,24"||types.join()!=="90,65,8"||b!==9)throw Error([n,types,b]);
```
