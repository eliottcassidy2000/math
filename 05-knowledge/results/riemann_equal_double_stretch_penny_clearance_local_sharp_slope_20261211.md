# Equal double stretches incur an extra first-order clearance cost

2026-12-11. Continue the triangular-density realization of the [(r,s,1) subdivided honeycomb](https://github.com/eliottcassidy2000/math/commit/2c52b4e0e9ecda1e1a947ddcfb1ca7b2309f317c), and contrast the [three-site clearance calculation](https://github.com/eliottcassidy2000/math/commit/8a42593b8081aeff1757361544de51151fa32583). Work in the specific one-row triangular registry with two equal subdivisions (r,r,1), r≥2. Allow the long chains to bend, subject to their individual wires staying unit. If every nonedge must be at least 1+η apart, the exact local first-order infimum of the area per 2r-site cell is

    r√3 + [(4r+2)/√3] η + O_r(η²).

Here local means embeddings tending to the displayed triangular registry, with the same translational cell and labeled prescribed edges. The slope from summing Delaunay stretch requirements alone would be (4r−1)/√3: the registry costs an extra √3 in the coefficient. There is no claim that an inequivalent triangular registry or a larger period has the same optimum.

## Tangent strains are two cyclic directions

Let n=2r, a=(1,0), b=(1/2,√3/2), and s_0=√3/2. At the triangular limit write the phase sites as P_l=l a, with P_(l+n)=P_l+U, U=n a, and use a second lattice translation L=b−(r+1)a. The graph retains all the horizontal chain contacts and the single special slanted contact from P_0 to P_r+L. All horizontal links are unit throughout, including the wrap. At first order this means their x-velocity differences vanish. Write the vertical velocities of the phases as y_l=lτ+v_l, where v_l is n-periodic, and put w_l=s_0 v_l. Write X,Y for the x and y velocities of L. The two upward diagonals b,b−a starting at phase l have first-order length strains
     
    U_b + w_(l+r+1)−w_l,   U_b=X/2+s_0(Y+(r+1)τ),
    U_c + w_(l+r)−w_l,     U_c=−X/2+s_0(Y+rτ).

The prescribed slant says w_r−w_0=−U_c. Every b strain, and every other b−a strain, must be at least 1 for unit-rate clearance. The area derivative is n(U_b+U_c)/√3, either directly from det(U,L) or by summing the two sets of strains. The horizontal strains vanish exactly.

## A short path certificate and an attaining velocity

Write U_b=1+u and U_c=1+v. Sum the b inequalities to get u≥0. The r-step map on Z/(2r) has two-point orbits; at least one orbit avoids the special edge (since r≥2), so its two inequalities give v≥0.

There is a path from phase 0 to phase r with r steps of size r+1. If r is even these steps suffice. If r is odd, insert one ordinary r-step after the first r+1 step. Indeed r(r+1) is r or 0 modulo 2r according as r is even or odd. The inserted edge never starts at 0. Summing the allowed strain inequalities along this path, and using w_r−w_0=−(1+v), gives

    r u≥1+v   if r is even,
    r u≥1     if r is odd.

Hence U_b+U_c≥2+1/r. For equality set U_b=1+1/r, U_c=1 and use the explicit periodic potential

    w_0=0, w_r=−1,   w_j=w_(j+r)=−j/r  for 1≤j<r.

The ordinary r-steps have nonnegative potential difference; the special one has difference −1. A step r+1 advances the residue modulo r by one, so its difference is never less than −1/r. This proves all constraints and the first-order coefficient.

## Realize it as unit wires and justify the local lower bound

For the upper bound choose τ=0, y_l=w_l/s_0. Starting at P_0=0, make the lth horizontal-chain step the unit vector with angle t(y_(l+1)−y_l); the entire period U is their sum. Choose the prescribed slant as a unit vector p(t) starting at b−a with derivative (1/r,1/(r√3)), tangent to the unit circle. Set L(t)=p(t)−P_r(t). Then its derivative is (1/r,(2+1/r)/√3), giving exactly the stated U_b,U_c. Taking t=η+C_r η² with large enough C_r handles the second-order errors on the finitely many nearby nonedges; the farther pairs retain a uniform margin. This gives an actual unit-wire packing, not only a tangent vector. Rational unit directions can approximate it after allowing an arbitrarily small strict clearance surplus.

For the lower bound, near this registry the unit wires are parametrized by the n horizontal-chain angles and the one slant angle, modulo overall rotation. A sequence competitive with the upper bound must have angle displacement O_r(η). Otherwise normalize its angles by a displacement much bigger than η. All triangular nearest-neighbor strains are nonnegative in the limit, including zero on the prescribed wires, while the area strain is zero. The area identity then forces every strain to vanish. An infinitesimal motion preserving all edges of the triangular lattice is rigid: each triangle is infinitesimally rigid, and adjacent triangles sharing an edge have the same rigid motion. After fixing the rigid-motion gauge the limiting nonzero angle displacement would therefore be zero, a contradiction. Equivalently compactness of the unit tangent sphere gives a positive uniform area slope on the cone of nonzero allowable motions. Dividing the actual strains by η now introduces only O_r(η) errors. The preceding finite path certificate (with these errors) gives the lower area coefficient up to O_r(η²).

The obstruction comes from winding a path through angular displacement residues, not from any change of the contact graph. It shows why triangle-by-triangle balancing need not be attainable in an enlarged periodic cell.

## Exact tangent replay

```js
let tested=0;
for(let r=2;r<=200;r++){
 const n=2*r, w=Array.from({length:n},(_,j)=>j===r?-r:-(j%r));
 const A=j=>(j+r+1)%n, B=j=>(j+r)%n;
 let total=0;
 for(let l=0;l<n;l++){
  const g=r+1+w[A(l)]-w[l],h=r+w[B(l)]-w[l];
  if(g<r||(l===0?h!==0:h<r))throw Error("clearance strain");
  total+=g+h;
 }
 if(total!==r*(4*r+2))throw Error("area slope");
 let x=0;for(let j=0;j<r;j++){x=A(x);if(r%2&&j===0){if(x===0)throw Error("special edge");x=B(x);}}
 if(x!==r)throw Error("modular certificate path");
 tested++;
}
console.log({tested});
```
