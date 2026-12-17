# Generic Artin–Hasse blocks: exact Smith arithmetic and the lost mixed-grade quotient

Extend the [marked Artin–Hasse splitting](https://github.com/eliottcassidy2000/math/blob/c63411482b421c86199b281ace4c3fd8e7c6056c/research/project03-artin-hasse-residue-block-relative-smith.md) and [the first mixed-grade integral witnesses](https://github.com/eliottcassidy2000/math/blob/2250edba73bb4ce21f5f534c4892a350470f8d7d/research/project03-marked-mixed-grade-overlap-crt-witnesses.md). Work over Z_p in the same local chart. The [classical integral Artin–Hasse coordinate](https://www.math.ias.edu/~lurie/205notes/Lecture7-Exponential.pdf) preserves the tame lattice and the named wild powers. Put n for the number of grades in the block, j∈{1,…,p−1} for its first grade, with n≤p. If **j≥n−1**, the relative exponents are exactly
```
−(n−1), −(n−3), …, n−3, n−1.
```
In that same generic block, write A for the tame lattice, B for the wild lattice, and D for the sublattice obtained by clearing denominators independently in each named wild grade while retaining its coefficient otherwise. The quotient **(A∩B)/D** has exactly **max(0,n−2h) cyclic factors of order at least p^h** for h≥1. Thus the failure of grade-by-grade clearing is not only an index: at n=5 it has type (p²,p,p), and at n=7 type (p³,p²,p²,p,p). This computes an integral local comparison, not its global Frobenius or height compatibility.

## Southwest Vandermonde minors give every generic exponent

The Artin–Hasse next term after Y/p occurs at Y^(p+1), above the orders needed when n≤p. Index rows i and columns c from zero. The block is
```
G_(i,c) = p^(c−i) M_(i,c),    M_(i,c) = binom(j+c(p−1),i−c).
```
Set entries above the diagonal to zero. Any k-minor has valuation ≥−k(n−k), since the maximum possible sum of selected row numbers minus selected column numbers is k(n−k). Select the last k rows and first k columns. Because n≤p, reduction of its binomial numerator modulo p is binom(j−c,i−c). This equals binom(j,i) (i)_c/(j)_c, with falling factorials; it is also zero for i<c. If j≥n−1 all the divided row and column factors here are units. After their removal the determinant is the Vandermonde of the distinct row indices, since (i)_c is monic of degree c. It is a unit. Hence the least k-minor valuation is −k(n−k). Its successive differences are the displayed exponents. The same calculation shows every southwest rectangle of M has maximal rank modulo p, using its maximal square corner.

## The exact group missed by clearing each grade alone

The largest denominator in column c is p^(n−1−c), because its bottom coefficient attains that valuation. In physical row coordinates the independently cleared lattice has generator matrix diag(p^(n−1−i)) M. Write a vector in the cleared basis as x. Then the finite obstruction group consists of x modulo Z_p^n subject to the two conditions
```
x_c ∈ p^(−(n−1−c)) Z_p,   (Mx)_i ∈ p^(−(n−1−i)) Z_p.
```
To count its elements killed by p^h, take x=p^(−h)y, reducing y modulo p^h. At digit ℓ=0,…,h−1, the unknown digits of y occupy only the first t=max(0,n−h+ℓ) positions, and the last n−t positions of the digit of My must vanish. The matrix for that solve is the southwest rectangle just proved to have maximal rank. While t≤n/2, all earlier digits were zero, so the only solution is zero. Once t>n/2 the map is onto; it lifts every earlier carry with exactly p^(2t−n) choices. Thus the log cardinality of the p^h-kernel is the sum of max(0,2t−n) through t=n−1, with t starting at max(0,n−h). Its increment when h increases is max(0,n−2h), giving the precise cyclic-factor count. For n=3 this recovers one mixed F_p direction on each generic three-grade block; the count at larger n measures mixed lifts not seen by the one-grade budget.

## All exceptional blocks through n=10, uniformly in the prime

A finite symbolic calculation handles j<n−1 for n≤10 **simultaneously for all odd p≥n**, not by testing a finite list of primes. Replace p by an indeterminate T, multiply all M entries by (n−1)! (which is a p-unit), expand every selected minor exactly in Z[T], and take its first nonzero T coefficient. At given size k, let e be the least Laurent order after row and column shifts. Every specialized minor has valuation ≥e. Equality holds as soon as the gcd of first coefficients over the minors of exact order e is prime to p. The code below computes those gcds and checks that they have no factor ≥n in the cases tabulated. This gives the entire Smith list by differencing the printed minor valuations; it also gives the following compact index law.

At N=n(p−1), both overlap indices are p raised to the exponent in the last column. A positive or negative skew in the individual channel lists is not detected by their equal total indices.

| n | Generic log index in one block | Exceptional block indices, in increasing j | Total log index |
|---:|---:|---|---:|
| 4 | 4 | 2,3 | 4p−7 |
| 5 | 6 | 4,4,5 | 6p−11 |
| 6 | 9 | 6,6,7,8 | 9p−18 |
| 7 | 12 | 9,9,9,10,11 | 12p−24 |
| 8 | 16 | 12,12,12,13,14,15 | 16p−34 |
| 9 | 20 | 16,16,16,16,17,18,19 | 20p−42 |
| 10 | 25 | 20,20,20,20,21,22,23,24 | 25p−55 |

Equivalently in these certified rows, the exception discount from floor(n²/4) is min(floor(n/2),n−1−j). This is a concrete all-order conjecture outside the certificate range. The generic claim and the mixed quotient preceding this table were proved for all n≤p without that conjecture.

## Archive moves

- [Factorial-price simplex decoding](https://github.com/eliottcassidy2000/math/blob/fe65ab398eca21ca1e53ebb9f5e71c352879e343/05-knowledge/results/harmonic_minimal_palette_vandermonde_integral_factorial_decoder_20261210.md): keep the falling-factorial basis integral and test the actual corner determinant, not just the number of output grades.
- [Dyadic path-cover Smith ports](https://github.com/eliottcassidy2000/math/blob/fe65ab398eca21ca1e53ebb9f5e71c352879e343/05-knowledge/results/slack_seminar_path_cover_fixed_divisor_smith_exact.md): there the monic Newton transform is integral and factors the scalar loss. Here it is full-rank southwest rectangles that keep the lift cost stable through each retained digit.
- [Signed golden frieze covers](https://github.com/eliottcassidy2000/math/blob/fe65ab398eca21ca1e53ebb9f5e71c352879e343/05-knowledge/results/signed_golden_frieze_cover_20261205/README.md): compute the actual intersection in the same marked comparison before reading the quotient. The equal total index does not identify how the integral lifts are glued between primes.

## Exact symbolic replay

```js
const add=(a,b,sign=1)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+BigInt(sign)*(b[i]??0n));
const mul=(a,b)=>{let z=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return z;};
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function profiles(n,j){const fact=[1n];for(let k=1;k<n;k++)fact.push(BigInt(k)*fact[k-1]);const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,c)=>{
 if(i<c)return [0n];let k=i-c,z=[fact[n-1]/fact[k]];for(let x=0;x<k;x++)z=mul(z,[BigInt(j-c-x),BigInt(c)]);return z;}));
 const P=new Map(), pc=k=>{let w=0;for(;k;k&=k-1)w++;return w;},idx=m=>31-Math.clz32(m&-m);
 function det(I,J){if(!I)return [1n];let key=I*(1<<n)+J;if(P.has(key))return P.get(key);let i=idx(I),z=[0n],sign=1;for(let k=J;k;k&=k-1){let j=idx(k);if(A[i][j].some(Boolean))z=add(z,mul(A[i][j],det(I^(1<<i),J^(1<<j))),sign);sign=-sign;}P.set(key,z);return z;}
 let minima=[];
 for(let k=1;k<=n;k++){let best=Infinity,g=0n;for(let I=1;I<1<<n;I++)if(pc(I)===k)for(let J=1;J<1<<n;J++)if(pc(J)===k){const d=det(I,J),o=d.findIndex(x=>x!==0n);if(o<0)continue;let shift=0;for(let i=0;i<n;i++)shift+=(i*((J>>i&1)-(I>>i&1)));let v=o+shift;if(v<best){best=v;g=0n;}if(v===best){g=gcd(g,d[o]);}}minima.push([best,g]);}
 return minima;}
for(let n=4;n<=10;n++)for(let j=1;j<=n-2;j++){
  const rows=profiles(n,j), orders=rows.map(x=>x[0]);
  for(const [_,g0] of rows){
    let g=g0;
    for(let i=2n;i<BigInt(n);i++)while(g%i===0n)g/=i;
    if(g!==1n)throw Error("an unaccounted prime");
  }
  const mass=-Math.min(...orders);
  if(mass!==Math.floor(n*n/4)-Math.min(Math.floor(n/2),n-1-j))
    throw Error("mass");
  console.log(n,j,orders.map((a,i)=>a-(orders[i-1]??0)));
}
```
