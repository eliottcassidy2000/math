# One marked three-arm seam reads the Toda Gram defect and the Coxeter clock

This is a finite lattice transfer from the [Affine Toda manuscript](https://github.com/TrishenGunaratnam/Integrable-qfts/blob/main/Integrability%20of%20Affine%20Toda%20models/Integrability%20of%20Affine%20Toda%20models.tex) (primitive neutral relation in its affine Gram matrix) and the [magnetic Ising manuscript](https://github.com/TrishenGunaratnam/Integrable-qfts/blob/main/Exceptional%20E8%20Lie%20symmetry%20in%20the%202d%20Ising%20model/E8-Toda-Ising-Conjecture.tex) (Coxeter data for its proposed charges and mass atoms). It does not reproduce the constructive-QFT estimates, charge operators, or identifications of spectra. Those use substantially more than a marked lattice. The point here is to put the workshop's (2,3,5)/(2,3,6)/(2,3,7), integral Frobenius marks, and dynamical comparison in one checkable frame.

## The static seam: positivity, the marked lift, and the integral cokernel

Let T(p,q,r) have one center and three A-type arms of p-1,q-1,r-1 vertices. Put G=2I-A, using the same ordered vertices throughout. The A_(p-1) block is positive definite with determinant p and adjacent-to-center inverse entry (p-1)/p. Eliminating the three arms leaves the scalar
```
delta = 1/p + 1/q + 1/r - 1,
det G = pqr delta.
```
Thus the three particular rungs above are positive definite with determinant 1, positive semidefinite of corank one, and of signature (9,1) with determinant -1, respectively. This is a literal spherical/Euclidean/hyperbolic transition in the *Gram form*, not a geometric equivalence with a tournament.

At delta=0 a neutral vector with center coordinate t is forced down an arm of parameter p to be t(p-j)/p at distance j. Its primitive integral lift has t=lcm(p,q,r). In particular the central marks of the affine stars (2,3,6), (2,4,4), (3,3,3) are respectively 6,4,3. Changing bases independently at the ends would erase this shared central normalization.

For the entire cokernel use endpoint generators a,b,c and center x. The path relations have unit pivots and leave p a=q b=r c=x. The center relation is a+b+c=x. Eliminate x: the presentation is diag(p,q,r)-J, with J the three-by-three all-ones matrix. There is a unit entry; the ideal of two-by-two minors is (p,q,r), since it contains each of p,q,r up to sign and every minor is in that ideal. Thus the two remaining Smith slots are
```
g = gcd(p,q,r),     |pqr delta|/g,
```
with last slot zero in the affine case. The affine groups are Z, Z+Z/2, and Z+Z/3, respectively. Same real corank does not mean same integral gluing. Over Z/m the neutral solutions are read from the same Smith slots, rather than inferred from rank over Q.

## The dynamic seam: the same arms with the frieze parameter inserted

Multiply the simple reflections of one color and then the other; same-color reflections commute. With N the bipartite rectangular adjacency block, the product (black after white) is
```
C = [[NN^t-I, -N], [N^t, -I]].
```
By a block determinant, det(zI-C) equals the determinant with diagonal z+1 and off-diagonals -sqrt(z) along edges. This identity is polynomial, including at z=-1. The length-(m-1) arm determinant is [m]_z=1+z+...+z^(m-1) from the two-term continuant recurrence. It is the same determinant recurrence as a path frieze; its adjacent minor identity is [m]_z^2-[m-1]_z[m+1]_z=z^(m-1). The central Schur complement now gives
```
det(zI-C) = [p]_z [q]_z [r]_z
    * (z+1-z([p-1]_z/[p]_z+[q-1]_z/[q]_z+[r-1]_z/[r]_z)).
```
Specialization z=1 gives the static defect. For the three rungs, direct expansion gives Phi_30(z), (z-1)^2 Phi_2(z) Phi_3(z) Phi_5(z), and the reciprocal degree-ten polynomial
```
z^10+z^9-z^7-z^6-z^5-z^4-z^3+z+1.
```
The last is Lehmer's polynomial. Its reciprocal form descends via s=z+1/z to s^5+s^4-5s^3-5s^2+4s+3, with sign changes on (-2,-15/8),(-3/2,-11/8),(-5/8,-1/2),(7/8,1),(2,9/4). They are disjoint and exhaust degree five, so the hyperbolic rung has exactly one reciprocal pair off the circle. The extra arm vertex does not preserve the finite clock.

## An integral extension: every named E8 vertex is a full cyclic mark

For T(2,3,5) take order (center, short arm, two-arm vertices, four-arm vertices), within each arm moving outward. With black the center color, every vertex vector e_i has a unimodular Krylov array (e_i,C e_i,...,C^7 e_i): the eight determinants for this convention are all -1. In particular this is not just one rational eigenvector having all components nonzero. There is an integral isomorphism Z[z]/Phi_30 -> Z^8 for *each* named mark. One exact replay is below.

Therefore modulo 3 each primitive tenth root is accompanied by one length-two Jordan block; modulo 5 each primitive sixth root by one length-four block. Indeed Phi_30 reduces to Phi_10^2 mod 3 and Phi_6^4 mod 5, and the reductions are still cyclic. Diagonalizing away the nilpotent part would lose factors 3 and 5 from the actual order. The order of C (and of every marked vertex) is 30 modulo every odd prime. It is 15 modulo 2 because Phi_30 reduces to Phi_15; modulo 4 the order is 30 since C^15=-I. Thus the only modulus m>=2 where the marked order is not 30 is m=2. This is an explicit eight-coordinate instance of retaining an integral operator rather than replacing it by ramified scalar lines. The geometric source of the neutral mark and the spectral source of the primitive-thirtieth clock are related by the same star, not interchangeable.

```js
const adj=[[]],color=[0];
for(const p of [2,3,5]){
  let last=0;
  for(let d=1;d<p;d++){
    const i=adj.length;
    adj.push([last]); adj[last].push(i); color.push(d%2); last=i;
  }
}
function C(v) {
  v=v.slice();
  for(const b of [1,0]) for(let i=0;i<8;i++) if(color[i]===b)
    v[i]=-v[i]+adj[i].reduce((s,j)=>s+v[j],0n);
  return v;
}
function det(A){
  A=A.map(row=>row.slice()); let old=1n,sign=1n;
  for(let k=0;k<7;k++){
    if(!A[k][k]){const i=A.findIndex((r,i)=>i>k&&r[k]);if(i<0)return 0n;[A[i],A[k]]=[A[k],A[i]];sign=-sign;}
    const p=A[k][k];
    for(let i=k+1;i<8;i++)for(let j=k+1;j<8;j++)
      A[i][j]=(A[i][j]*p-A[i][k]*A[k][j])/old;
    old=p;
  }
  return sign*A[7][7];
}
for(let i=0;i<8;i++){
  let v=Array.from({length:8},(_,j)=>BigInt(i===j)),K=[];
  for(let j=0;j<8;j++){K.push(v);v=C(v);}
  if(det(K)!==-1n)throw Error("wrong cyclic mark");
}
```

## Archive use

- [Prime-layer phase cuts](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923): keep the same shared cut coordinate; here it is the center, not independently normalized endpoints.
- [The divisor-clock/Fibonacci transfer](https://github.com/eliottcassidy2000/math/commit/020dcabbc1ec278a8722ebf1c97ee6c49008bfe0): transfer a clock by an explicit characteristic operator, then test integral cyclicity and prime fibers separately.
- [Joint Newton/Smith height](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd): keep reduced rank and integral defects distinct. Here three affine stars give the same real nullity, but the two Smith slots distinguish them.

A tournament comparison must carry structured edge labels or a fixed reference basis: orientations on the underlying tree alone cannot distinguish an integral shear. No physical scattering factor, asymptotic completeness, or probability-law comparison follows from these finite determinant identities.
