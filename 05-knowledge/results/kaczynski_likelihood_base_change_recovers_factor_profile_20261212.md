# Scalar likelihood tomography by finite-field base change

Extend [Shannon's likelihood trade lattice](https://github.com/eliottcassidy2000/math/blob/96153f230ec01be413f3db63bee40fa86d0d03f5/05-knowledge/results/shannon_half_polynomial_likelihood_trade_lattice_20261212.md). One exact likelihood of a half-polynomial hides many factor profiles. But keeping its exact likelihood after extensions of degrees 1 through m recovers the entire degree–multiplicity profile for a half-polynomial of degree m. No method using only such likelihoods can recover the names of the factors. The largest extension degree needed is **linear in m** in the worst case, even with unlimited adaptive observations below that degree.

## A triangular decoder

Write b_(d,s) for the number of original degree-d irreducibles of multiplicity at least s. A degree-d factor splits over the degree-k extension into g=gcd(d,k) factors of degree d/g. Thus the recovered slot at index e after that extension is
```
c_e^(k) = sum_(d: d|e gcd(d,k)) gcd(d,k) · b_(d,e gcd(d,k)/d).
```
Every extended exact likelihood determines its slots by the primitive-prime argument in the linked note. Work in ascending original slot j=d s. For each divisor k of j, observe e=j/k in extension degree k. Each term in that slot came from original j'=e gcd(d,k)≤j. Subtract the already decoded smaller slots. The remaining terms have gcd(d,k)=k and hence are exactly
```
k · sum_(k|d|j) b_(d,j/d).
```
The upper-divisor sums invert by ordinary Möbius inversion (or descending divisors). This recovers all b_(d,s); differencing s gives the exact multiplicity profile. The finite-field extensions are input reads, not an assertion that a scalar likelihood descends compatibly without them.

## One missing prime degree can hide a whole trade

For an original slot j and d|j, let D_(j,d)=E_(d,j/d)−E_(d,j/d−1), with E_(d,0)=0: it changes only slot j at the base field. Define
```
Xi_j = sum_(d|j) mu(j/d) D_(j,d).
```
After extension by k, D_(j,d) contributes gcd(d,k) to slot j/gcd(d,k). If j does not divide k, choose a prime whose exponent in k is smaller than in j. The nonzero Möbius terms pair the full exponent of that prime in d with one less; their gcd(d,k) is the same, so they cancel. Thus Xi_j is invisible to every extension degree not divisible by j. Its total polynomial degree change is φ(j).

For any odd prime p, Xi_p−Xi_(2p) has zero total degree. It compares the following two realizable profiles of degree 7p−2 (each (d,s) stands for one named degree-d factor of multiplicity s):
```
(1,p−1), (1,2p−1), (2,p),   (p,2)
(1,p),   (1,2p),   (2,p−1), (2p,1).
```
Both fit even the binary factor supply. They agree at every degree k not divisible by p. They disagree at every degree divisible by p: for such odd k their signed slot difference is p at slot 1 minus 1 at p; for such even k it is −p at 1, p at 2, 1 at p, and −1 at 2p. Thus even an adaptive read has no distinguishing observation below p. For every sufficiently large m, Bertrand's postulate gives an odd prime p between roughly m/14 and m/7, leaving room to pad by the same fresh irreducible of degree at least three. This proves the linear lower bound for arbitrary sufficiently large m.

There are two distinct cancellation structures here. [Prime-degree decay denominators](kaczynski_prime_degree_clock_denominator_erasure_and_budget_read_20261212.md) can hide old independent clocks through cross-cancellation in rational arithmetic. Here base change literally moves multiplicity slots; Möbius cancellation can hide the same trade from every nonsaturating degree even though each individual likelihood exactly recovers the slots it was given.

```js

function gcd(x,y){while(y)[x,y]=[y,x%y];return x;}
function bslots(profile,k,m){
 let v=Array(m+1).fill(0);
 for(const [d,s] of profile){const g=gcd(d,k);for(let j=1;j<=s;j++)v[j*d/g]+=g;}
 return v;
}
function dec(profile){
 const m=profile.reduce((a,[d,s])=>a+d*s,0);
 const rows=Array.from({length:m+1},(_,k)=>k?bslots(profile,k,m):null);
 let b=Array.from({length:m+1},()=>Array(m+1).fill(0));
 for(let j=1;j<=m;j++)for(let k=j;k>=1;k--){
  if(j%k)continue;const e=j/k;let z=rows[k][e];
  for(let d=1;d<=m;d++){const g=gcd(d,k),h=e*g;if(h<j&&h%d===0)z-=g*b[d][h/d];}
  if(z%k)throw Error("fraction");
  z/=k;for(let d=2*k;d<=j;d+=k)if(j%d===0)z-=b[d][j/d];
  b[k][e]=z;
 }
 for(let d=1;d<=m;d++)for(let j=1;j<=m;j++){
  const z=profile.filter(([u,s])=>u===d&&s>=j).length;if(b[d][j]!==z)throw Error([d,j,z,b[d][j]]);
 }
}
for(const p of [3,5,7,11]){
 const A=[[1,p-1],[1,2*p-1],[2,p],[p,2]],B=[[1,p],[1,2*p],[2,p-1],[2*p,1]],m=7*p-2;
 for(let k=1;k<=2*m;k++){const eq=String(bslots(A,k,m))===String(bslots(B,k,m));if((k%p!==0)!==eq)throw Error([p,k]);}
 dec(A);dec(B);
}
console.log("decoded eight profiles; separating degrees exactly the multiples of p in the replay");
```
