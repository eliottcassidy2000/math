# Exact two-axis cost and jet rank of one Project 11 Witt collision bucket

This upgrades the [leading-order simplex](https://github.com/eliottcassidy2000/math/blob/513468f275f608815d2114f47d288d0a5a473c14/research/project11-long-jet-product-support-simplex.md) and the [quadratic first repair](https://github.com/eliottcassidy2000/math/commit/d4ce0894) to an exact capped-span computation in one specified family of **literal source polynomials**. Work with the marked source contrasts and an unscaled weight p^i for X_i,Y_i (divide by p^m to compare the source convention):
```
E = X_1
A = X_3 − Y_0^(p³−p²) X_2
B = X_4 − Y_0^(p⁴−p³) X_3.
```
These are the [actual third-frame source contrasts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/092655786fe6ef99f789c242424c369d55e9d170/sources/project11-third-shear-long-jet-marked-carry-contrasts.md), before specialization.

## Literal span and caps

Fix a primitive collision segment j=0,…,L of exponent triples
```
(e_j,a_j,b_j) = (e_0−3j, a_0+3j, b_0−2j).
```
All exponents must be nonnegative. They have the same third-frame order s. Set
```
W_0 = p e_0 + p³ a_0 + p⁴ b_0,       m_0 = p e_0 + p² a_0 + p³ b_0,
λ = 2p⁴ + 3p − 3p³,                  δ = 2p³ + 3p − 3p².
```
Fix any homogeneous total weight W. A word exists with a nonnegative Y_0 donor iff W≥W_0−jλ. Define it by
```
F_j = Y_0^(W−W_0+jλ) E^(e_j) A^(a_j) B^(b_j).
```
For any nonzero linear combination of these words the **exact** two extreme degrees are
```
deg_X = W_0 − λ min(support),
deg_Y = W − m_0 + δ max(support).
```
Therefore the (Xcap,Ycap) intersection is the span of the individual words with
```
0≤j≤L,   W≥W_0−jλ,    Xcap≥W_0−jλ,    Ycap≥W−m_0+jδ.
```
This is an interval, possibly empty. In this span a combination cannot bring a word back under a cap by cancellation. Proof: a single word has a unique top-X monomial (select both raw high terms) and a unique bottom-X monomial (select both low terms). Their coefficients are ±1. Both X weights decrease strictly along the segment. The lowest active index uniquely owns the top-X monomial; the highest active index uniquely owns the bottom-X monomial, hence top Y at fixed W. This argument works over every field, even though the short jet claim below needs p≥7.

## Rank and depth after caps

For p≥7 use the [common rational tail](https://github.com/eliottcassidy2000/math/blob/e027dde06b8deeb24e1df0668a532d618933974e/research/project11-third-shear-rational-tails-at-moving-carry-orders.md) and the first repair (also [coefficient replay](https://github.com/eliottcassidy2000/math/commit/95791e84)). After factoring the unit Y_0^W in the third frame, adjacent F_j have the same leading valuation, and their normalized unit ratio is
```
Φ = −24 A(z)^3 / (E(z)^3 B(z)^2)
  = 1 − z²/120 + O(z³).
```
Here the arguments z denote the specialized coordinates only; division is not used to construct the input rows. For a capped interval of length r starting at j_0, use the forward differences of the rescaled rows (-24)^i F_(j_0+i). The k-th difference specializes to F_(j_0)(z)(Φ−1)^k up to its common unit. The differences are a unit-triangular basis with exact distinct orders s,s+2,…,s+2(r−1). Modulo z^N, the rank is min(r,max(0,ceil((N−s)/2))). One can equally form the differences by powers of the homogeneous polynomial (−24 Y_0^λ A³−E³B²), multiplying by the remaining named monomial. The rank assertion on the quartic Witt specialization is a formal valuation calculation within the source long-jet window: take N≤p² and N≤s+p−3 when using the cited short rational tails. Only the first two coefficients of the ratio are needed for the differences. The explicit p=7 example at N=48 satisfies this window.

**First bucket at p=7.** The first two-word combination, with s=45, has minimal homogeneous weight W=4,823. Its two-word pivot costs Xcap≥4,823 and Ycap≥4,676; the E³B² arm alone needs Ycap≥4,116, but has only order 45. Cutting Ycap to 4,675 loses the order-47 pivot entirely in this span. The extrema checks were replayed for 720 expanded rows and 4,284 nonzero supports over primes 7,11,19.

```js

let rows=0,sums=0;
for(const p of [7,11,19])for(let a=0;a<=1;a++)for(let e=0;e<3;e++)for(let b=0;b<2;b++)for(let L=1;L<=5;L++){
 const e0=e+3*L,b0=b+2*L, W=e0*p+a*p**3+b0*p**4;
 const lambda=2*p**4+3*p-3*p**3, delta=2*p**3+3*p-3*p**2;
 const m0=e0*p+a*p**2+b0*p**3;
 const vec=[];
 for(let j=0;j<=L;j++){
  const ej=e0-3*j,aj=a+3*j,bj=b0-2*j,M=new Map();
  function choose(n,k){let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;}
  for(let i=0;i<=aj;i++)for(let k=0;k<=bj;k++){
    const key=ej*p+(aj-i)*p**3+i*p**2+(bj-k)*p**4+k*p**3;
    const c=choose(aj,i)*choose(bj,k)*((i+k)%2?-1n:1n);
    M.set(key,(M.get(key)??0n)+c);
  }
  for(const [x,c] of M)if(c===0n) M.delete(x);
  if(Math.min(...M.keys())!==m0-j*delta||Math.max(...M.keys())!==W-j*lambda)throw Error("extrema");
  vec.push(M);rows++;
 }
 for(let S=1;S<(1<<vec.length);S++){
  const sel=[],sum=new Map(),P=BigInt(p);
  for(let j=0;j<vec.length;j++)if(S>>j&1){
    sel.push(j);
    for(const [x,c] of vec[j])sum.set(x,((sum.get(x)??0n)+BigInt(j+1)*c)%P);
  }
  const xs=[...sum].filter(x=>x[1]!==0n).map(x=>x[0]);
  if(Math.min(...xs)!==m0-sel.at(-1)*delta||Math.max(...xs)!==W-sel[0]*lambda)throw Error("sum");
  sums++;
 }
}
console.log({rows,sums});
```

**Boundary of the result.** This treats one collision segment, with common weight paid on the named Y_0 rail. Other buckets, other supporting monomials, different homogeneous repairs, positive input-digit increments, and full M41697 membership are not tested. In particular, a repair at prime 19 using another bucket is not ruled out. Useful next step: identify a small joint row space for two neighboring buckets, and test whether their extreme X/Y monomials can coincide. That is where a cap cancellation might become available rather than being excluded by the argument above.

## Sparse addresses after the caps

The caps give an interval; a separate address filter might leave holes. Inspired by the [odd norm-one cubic address census](https://github.com/eliottcassidy2000/math/blob/93ff39db4e36d96013bf64e31d39d55dcb452f8d/research/odd-board-cubic-transposition-exact-odd-address-count.md), keep the index set, not just its cardinality. In this Witt bucket, if r retained indices are all distinct modulo p, the **same rank formula** holds. To see it, let x=Φ−1 (of order 2). After dividing by one common leading unit, the retained columns are (1+x)^j. The coefficients of x^k, k=0,…,r−1, are binom(j,k). The determinant of this matrix is the Vandermonde on the residues j divided by the product of k!, hence nonzero over F_p. Any shorter prefix of rows also has full row rank. If indices coincide modulo p then their columns agree modulo x^p since (1+x)^p=1+x^p. Consequently in a read of length N−s≤2p, replace r by the **number of distinct residues**, and use the same rank formula. Example at p=7: {0,1} and {0,7} both have two addresses, but at N=s+3 they give ranks 2 and 1 respectively whenever the indicated words and jet fit. This is a unit-model example, not a literal bucket in the p² window. In fact a full primitive step count ≥p forces s≥6p² from the two B factors per step, so **residue aliases of this kind cannot occur in one literal bucket below p²**. Thus any thinning of a literal bucket that fits the proved window leaves the rank determined by its surviving count; prime-residue aliasing is an obstruction only outside that range. No assertion is made that the cubic filter acts on these particular exponent indices.
