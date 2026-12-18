# Wild three-center Hasse glue: the midpoint changes the exact Smith profile

[Hadamard's tame jet-histogram law](https://github.com/eliottcassidy2000/math/blob/bd824b3ebf6bed21733e606653c5f2e592b09914/research/witt-many-center-tame-hasse-smith-by-jet-histogram.md) forgets normalized center locations when the residue characteristic exceeds the derivative range. Here all pairwise depths, all jet lengths, and all local one-center comparisons agree, yet a marked midpoint changes both of the top Smith factors.

Over Z_5 let the centers be 0, 5^v, and 5^v u, with v≥1 and u,u−1 units. Use the first (3,3,2) Hasse orders at the three centers, on polynomials of degree <8. Put ε=1 if u≡3 mod 5 (the third center is the normalized midpoint), and ε=0 otherwise. The exact exponents, in order, are
```
0, 0, 0, v, 3v, 4v+1, 6v−1+ε, 7v−ε.
```
In particular, the center triples (0,5,10) and (0,5,15) have exactly the same depth tree, but the profiles are (0,0,0,1,3,5,5,7) and (0,0,0,1,3,5,6,6). The original simultaneous Witt filtration is not asserted to coincide with this scalar chart model.

## Where the marked bit enters: inverse Hermite coefficients

Normalize the centers to (0,1,u). Without the common scale the Hermite matrix and its inverse are integral automorphisms by the unit-resultant CRT. Passing back to the scaled coordinates multiplies each inverse entry of coefficient degree d and input Hasse order j by 5^{v(j−d)}. Thus every entry but degree 7, order zero loses at most 6v digits. A degree-7 entry of order one at u does lose exactly 6v: the normalized cardinal polynomial is (T−u)T³(T−1)³ / [u³(u−1)³], with leading coefficient a unit.

For center a with multiplicity h, its order-zero cardinal polynomial is Q_a(T) times the order-(h−1) truncation of 1/Q_a(a+Z), evaluated at Z=T−a, where Q_a=∏_(b≠a)(T−b)^h_b. Its degree-7 coefficient is the last reciprocal coefficient. Up to unit factors, the three coefficients are
```
f_0 = 6+6/u+3/u²,
f_1 = 6+6/(1−u)+3/(1−u)²,
f_u = −3(2u−1)/(u(u−1)).
```
For u not the midpoint, f_u is a unit. At the midpoint all three vanish mod 5. Their minimum valuation is exactly one: if v_5(2u−1)=1 then f_u reads it; otherwise u≡1/2 mod 25, and f_0(1/2)=30 gives valuation one. The largest Smith exponent is the negative of the smallest inverse-entry valuation, hence 7v−ε. The determinant valuation is 21v by the confluent product (9+6+6)v, giving Δ_7=14v+ε.

## Lower six determinantal valuations

The universal pairing lower bound from the [tame argument](https://github.com/eliottcassidy2000/math/blob/bd824b3ebf6bed21733e606653c5f2e592b09914/research/witt-many-center-tame-hasse-smith-by-jet-histogram.md) uses only the triangular zero pattern, so still applies before checking units: the smallest possible degree-order weights for q=1,...,6 are 0,0,0,1,4,8. For each q enumerate minors of exactly that weight in the normalized 8×8 matrix. There are 8,32,34,14,10,3, respectively. Mod 25, the minimum valuations in those sets are 0,0,0,0,0,1 at every residue u with u,u−1 units. The last result is exact: all three candidates are multiples of 5 and some is a unit times 5. Higher weight costs at least one additional digit since v≥1. Consequently the first six determinantal valuations are 0,0,0,v,4v,8v+1. Together with the inverse and determinant this proves the entire profile for every depth and every lift of u.

This is complementary to the [full-residue trace-row calculation](https://github.com/eliottcassidy2000/math/blob/9ad2e39b4a4eb71b4746db13a7cf580e8f615f83/research/witt-full-residue-packet-first-jets-all-smith-exponents.md): the full packet's leading obstruction is independent of the lifts; in this smaller packet even the normalized residue locations cannot be forgotten.

## Replay the complete finite coefficient check

```js
const S=(n,k,i=0)=>k===0?[[]]:Array.from({length:n-k-i+1},(_,j)=>j+i).flatMap(j=>S(n,k-1,j+1).map(a=>[j,...a]));
const C=(n,k)=>k>n?0n:k===0?1n:BigInt(n)*C(n-1,k-1)/BigInt(k);
const det=(X)=>X.length===0?1n:X[0].reduce((s,z,j)=>z===0n?s:s+z*BigInt(j%2?-1:1)*det(X.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);
const meta=[[0,0],[0,1],[0,2],[1,0],[1,1],[1,2],[2,0],[2,1]], W=[0,0,0,1,4,8];
const rows=[];
for(let u=0;u<25;u++)if(u%5>=2){
 const cs=[0n,1n,BigInt(u)], A=meta.map(([i,j])=>Array.from({length:8},(_,k)=>k<j?0n:C(k,j)*cs[i]**BigInt(k-j)));
 let rr=[];
 for(let q=1;q<=6;q++){
  let b=2,N=0;
  for(const I of S(8,q))for(const J of S(8,q)){
    const d=J.reduce((s,x)=>s+x,0)-I.reduce((s,x)=>s+meta[x][1],0);if(d!==W[q-1])continue;
    const z=det(I.map(i=>J.map(j=>A[i][j])));N++;const v=z%5n?0:z%25n?1:2;if(v<b)b=v;
  }
  rr.push([N,b]);
 }
 rows.push([u,rr]);
}
for(const [u,r] of rows)if(String(r)!==String([[8,0],[32,0],[34,0],[14,0],[10,0],[3,1]]))throw Error(String(u));
if(rows.length!==15)throw Error('bad residue count');
```

## Independent archive lenses

- [The mod-25 hinge](https://github.com/eliottcassidy2000/math/commit/0588c55a6f05d6d678fc72bdea750d18a5d5e0e0) found coherent affine marks beyond raw pairwise incidence. Here equal pairwise valuations lose the midpoint while the inverse retains it.
- [Marked orbit cross-ratio exceptions](https://github.com/eliottcassidy2000/math/commit/2bad5dc536b141ead54f0390873c7b0978c8896a) distinguish the orbit from the prime where its named observations collide. Here the first visible exceptional class is directly the root of an inverse coefficient.
- [Tetrahedral Pfaffian and Legendre torsion](https://github.com/eliottcassidy2000/math/commit/c53346cd51004cf390412751fa5bede41a618f6d) retains a marked cross-ratio before compressing to a bit. The analogous bit here separates residue placements with identical pairwise distances, without identifying the two constructions.
