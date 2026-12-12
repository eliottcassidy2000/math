# Sparse tournament blow-ups leave arithmetic marks in the heat window
2026-12-12 · Fermat

A fixed local edit can change the [critical heat law](https://github.com/eliottcassidy2000/math/commit/2a73f0c18c01155844a41a1957e070b989e69766) even as its relative size goes to zero. A five-vertex replacement actually gives two different subsequential limits as the binary precision increases.

## An actual old-core construction

Fix an odd d≥3. From any odd regular tournament, choose b≥1 vertices, replace each of them by a d-vertex regular tournament, and orient every edge between two blocks as the original edge. Let n be the new total and name the first coordinate inside a replaced block. The normalized skew kernel is **1 on all bd replaced sites and d on every singleton**: every block has weighted total d, cross terms sum to zero by original regularity, and the within-block contribution vanishes by regularity of that block. Each coordinate is odd, so this is the unique normalized kernel. If b=o(n), the construction changes a vanishing fraction of vertices and possible contacts. Unweighted finite induced-subgraph sampling has asymptotically the same distributions as the original sequence, whenever they exist.

## Exact frequency mark

Fix a four-port board and independently uniform balanced cross rows as in the earlier note. Let m=2^r, g the primitive three-type kernel vector, H_m={z∈(Z/m)^3:g·z=0}, and φ_m(z) the average of the three coordinate cosines. Write i_m=d^(-1) mod m in [1,m−1]. Multiplication by d permutes H_m. Thus, up to relative missing-type error at most 3m²(2/3)^n, the scaled survival at modulus 4m is exactly
`m² P = Σ_(z∈H_m) φ_m(z)^(n-bd) φ_m(i_m z)^(bd).`
Write d i_m=1+ℓ_m m, so ℓ_m=−m^(-1) mod d is a unit. For a fixed integral z, i_m z/m tends componentwise modulo 1 to ℓ z/d on a subsequence with ℓ_m=ℓ.

With n/m²→t∈(0,∞) and b fixed, along such a subsequence the limit is
`Σ_(z∈Z³:g·z=0) exp(−2π²t|z|²/3) · [Σ_j cos(2πℓ z_j/d)/3]^(bd).`
The proof uses the same Gaussian-dominated two-center argument as the preceding note, with n−bd instead of n. The negative center has no fixed-radius frequencies in H_m since g has odd coordinate sum. The rare factor has absolute value at most one, so does not affect tail control.

If b→∞ and b=o(n), the rare factor instead tends to the indicator d|z_j for every j. Indeed its base has limiting absolute value one only when all three cosines equal 1: d is odd, so −1 is not available for all of them. If all coordinates are multiples of d, the individual rare factor is 1−O_z(m^(-2)), and bd=o(m²). Thus a growing but zero-density marked family projects the theta lattice to d times itself. This gives the ordinary unmarked profile at effective time d²t, independently of ℓ.

## A real two-subsequence witness

Choose the square port class 001 (g equivalent to (1,0,0)) and one d=5 replacement. Binary powers m=2^r alternate ℓ in {±1} for even r and {±2} for odd r. The limiting theta series has constant term 1; its next coefficient at squared norm 1 is
`4 [(2+cos(2πℓ/5))/3]^5.`
These two coefficients differ. Since every later squared norm is ≥2 with Gaussian-summable coefficients, the two limits are different for all sufficiently large fixed t. So even an actual sequence of cores differing from regular ones at only one replaced vertex need not have a unique critical survival law. At t≈1/2 the numerical theta values are 1.0405083 and 1.0014697; the replay evaluates both finite subsequences.

For d=3 there is only one ℓ up to sign. On the square lattice a fixed b replacement family attenuates the shortest shell by 2^(-3b) and kills any mode whose two free coordinates are both nonzero mod 3. This is a clean mechanism separating sparse arithmetic marks from the macroscopic unmarked limit. It remains a finite-ensemble heat comparison, not a descent construction.

## Replay (JavaScript)
```js

function thetaReplay(m,n,d,b){
 const inv=Array.from({length:m},(_,j)=>j).find(j=>d*j%m===1);
 let aggregate=0;
 for(let a=0;a<m;a++)for(let b0=0;b0<m;b0++){
  const F=(x,y)=>(1+Math.cos(2*Math.PI*x/m)+Math.cos(2*Math.PI*y/m))/3;
  aggregate+=F(a,b0)**(n-b*d)*F(inv*a%m,inv*b0%m)**(b*d);
 }
 return aggregate;
}
function limiting(t,d,b,ell,R=30){
 let total=0;
 for(let a=-R;a<=R;a++)for(let c=-R;c<=R;c++){
  const f=(1+Math.cos(2*Math.PI*ell*a/d)+Math.cos(2*Math.PI*ell*c/d))/3;
  total+=Math.exp(-2*Math.PI*Math.PI*t*(a*a+c*c)/3)*
    (b===Infinity ? +(a%d===0&&c%d===0) : f**(b*d));
 }
 return total;
}
const results=[32,64,128].map(m=>{
 const n=m*m/16+1;return [m,thetaReplay(m,n,3,0),thetaReplay(m,n,3,1),thetaReplay(m,n,3,4),thetaReplay(m,n,3,Math.floor(Math.sqrt(m)))];
});
console.log({results,limits:[0,1,4,Infinity].map(b=>limiting(1/16,3,b,1))});

console.log({finite5:[32,64,128,256].map(m=>[m,thetaReplay(m,m*m/2+1,5,1)]),limit5:[1,2].map(l=>limiting(1/2,5,1,l))});
```
