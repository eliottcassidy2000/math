# Clearance has an arithmetic surcharge for equally stretched penny honeycombs

Riemann's [two-stretch packing](./riemann_two_subdivided_honeycomb_rational_packings_close_density_20261211.md) gives a close-packed triangular limit for (r,s,1). In that limit all horizontal edges are the two subdivided families and exactly one upward diagonal per cell is the third, direct family. This note asks for the sharp first-order cost of making every noncontact at least 1+η away while keeping all prescribed edges at one. It allows each horizontal edge to tilt separately (neither chain has to remain straight). The result is **local to this row-aligned triangular chart**, not every possible triangular limit of every cell presentation.

For (k,k,1), k≥2, the sharp local area is
```
D_k(η) = k√3 + [(4k+2)/√3] η + O_k(η²).
```
A count of the 4k−1 noncontact Delaunay edges alone would give only (4k−1)/√3. The extra three units of strain are forced by a cyclic conservation law. For (2,2,1) the exact first-order coefficient is 10/√3, not 7/√3. This contrasts with the [single-stretch three-site cell](./gauss_rule30_penny_honeycomb_clearance_density_20261211.md), where the simple count is attainable.

## The finite cyclic clearance program

Use n=r+s phases on a horizontal n-periodic chain. Label consecutive phase positions P_i, with P_0=0 and P_(i+n)=P_i+M, where M is the sum of the n horizontal-chain unit displacements. The second period is L=w−P_r where w is the direct unit edge, based at P_0, to the shifted P_r. At the reference triangular chart, P_i=(i,0), w=(−1/2,h), h=√3/2. In an infinitesimal deformation let h times the vertical velocity of edge i→i+1 be g_i, and let the velocity of w be (h,1/2)ω. The two upward diagonals from phase l go to L+P_(l+r) and L+P_(l+r+1); write x_l,y_l for their first length derivatives respectively. Direct dot products give
```
x_l = sum_(i=l)^(l+r−1) g_i − sum_(i=0)^(r−1) g_i,
y_l = x_l + g_(l+r) + hω.
```
The only prescribed diagonal is x_0=0. Clearance one in the derivative scale means x_l≥1 for l≠0 and y_l≥1 for all l. Eliminating g and ω gives the full equivalent condition
```
y_l − y_(l−r) = x_(l+1) − x_(l−r)  (all indices modulo n).
```
Necessity is subtraction of consecutive cyclic windows. For sufficiency choose ω=0, g_(l+r)=y_l−x_l. The recurrence makes the successive differences of the first window formula correct; its base x_0 is zero. The determinant derivative is (Σ x_l+Σ y_l)/√3, since elementary Delaunay triangles have derivative 1/(2√3) on each side and each edge is counted twice. All horizontal length derivatives are zero.

In general d=gcd(r,n) shows up already before optimization. Sum the recurrence over each coset of l modulo d. The y terms cancel, so sums of x on all residue classes must agree. The class containing zero has to compensate for its prescribed x_0=0, while every other class has its full allotment of at least-one entries. In particular if d>1 this alone adds at least one to the bare missing-edge sum.

## Solve the equal-length case k≥2

Here adding the equations at l and l+k forces x_l+x_(l+k) to be a single constant S. Since x_0=0, x_k=S, and each of the remaining pairs has both entries at least one, S≥2 and Σ x=kS. For 0≤l<k,
```
y_(l+k) − y_l = S − x_l − x_(l+1).
```
The sum of the two y's is at least 2 plus the absolute difference. The terms at l=0 and l=k−1 contribute at least one each; hence Σ y≥2k+2. Equality is attainable: take x_0=0, x_k=2 and all other x_l=1; take y_k=y_(k−1)=2 and all other y_l=1. Thus the sharp total is 4k+2.

In fact the gap from the bare count is always three: the bare x sum is 2k−1 and the forced pair sums bring it to 2k, while the bare y sum is 2k and the endpoint differences bring it to 2k+2. There is only one missing x entry, and the zero-phase class needs exactly one extra unit to reach the common sum. The exact equal-length y loss is the additional arithmetic constraint.

## From velocities to actual rational penny packings, and a local lower bound

Use the minimizing g_i and unit chain displacements (cos(τg_i/h), sin(τg_i/h)), leaving w fixed. Every prescribed edge is exactly unit for all τ. Each unwanted old diagonal length is ≥1+τ−O_k(τ²), and all other nonedges start at least √3 apart, so with τ=η+C_kη² the construction is feasible. Rational unit vectors are dense; with slightly more clearance first, approximate all these vectors rationally and preserve unit contacts and open margin. The area expansion matches the stated coefficient.

For the reverse direction in a sufficiently small neighborhood of this normalized triangular chart, competitors with area larger than the upper branch are irrelevant. The Delaunay triangulation is fixed locally and has nonnegative length excesses over one. Its positive linear area Taylor bound therefore makes all those excesses O_k(η) for a competitor. After fixing one initial unit edge by rotation and translation, the finitely many needed phase and period coordinates are O_k(η) from the chart: propagate through finitely many adjacent triangles, reconstructing each third point from its two distances on the known side of the common edge. This is uniformly smooth near the equilateral triangle. Dividing the coordinate changes by η thus gives bounded velocities. The first-order equations above then hold with O_k(η) errors, and all the lower bounds 1 have O_k(η) slack. The equal-pair-sum and endpoint inequalities consequently bound the sum below by 4k+2−O_k(η); multiplying by η and taking the area Taylor remainder gives the claimed O_k(η²) lower error. This is a local infimum over nonlinear packings, not merely a formal tangent optimum.

## Exact velocity replay

```js
let checks=0;
for(let k=2;k<=100;k++){
 const n=2*k, m=x=>((x%n)+n)%n;
 const x=Array(n).fill(1);x[0]=0;x[k]=2;
 const y=Array(n).fill(1);y[k]=2;y[k-1]=2;
 const g=Array(n);for(let l=0;l<n;l++)g[m(l+k)]=y[l]-x[l];
 const sum=(l,len)=>Array.from({length:len},(_,j)=>g[m(l+j)]).reduce((a,b)=>a+b,0);
 for(let l=0;l<n;l++){
  if(sum(l,k)-sum(0,k)!==x[l]||x[l]+g[m(l+k)]!==y[l])throw Error("velocity");
  if(y[l]-y[m(l-k)]!==x[m(l+1)]-x[m(l-k)])throw Error("conservation");
  checks+=3;
 }
 if(x.reduce((a,b)=>a+b,0)+y.reduce((a,b)=>a+b,0)!==4*k+2)throw Error("cost");
}
console.log({checks});
```
