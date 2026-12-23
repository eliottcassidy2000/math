# Independent binomial laws for fixed-order Paley distinguishing defects

Extends Hardy's [torus gcd](https://github.com/eliottcassidy2000/math/commit/2c5ae58cfcd2bd3255e49a7b512ffd5fca88e72e) and [order-seven Chebotarev density](https://github.com/eliottcassidy2000/math/commit/057cdc94a2813d99841c9fc324905baa10c25597). We use the exact cyclic-code defect theorem, not random signs. The argument gives a rigorous criterion and unconditional densities at new orders including 31, and independence across different eligible orders. This is not a prime-short-interval theorem.

Let r be an odd prime, m=ord_r(2) odd, d=(r−1)/2 and k=d/m. Choose representatives j=1,...,d of nonzero residue classes modulo ±1. For odd prime q≡7 mod8, q≡1 mod r, choose a primitive r-th root a∈F_q. Let
```
H_r(Z)=Σ_{j mod r: χ(1+a^j)=+1} Z^j.
```
The order-r contribution to the full Paley distinguishing-mask nullity is deg gcd(H_r,Φ_r) over F2. A different generator merely permutes reciprocal factors.

Define a d×d binary signature matrix S by
```
S_(u,j) = (v mod2) XOR [v>r/2], v=(u j mod r) in {1,...,r−1}.
```
**Theorem:** if the column rank of S modulo the constant-one line is d−k, the exact *relative Chebotarev distribution*, among q≡7 mod8, q≡1 mod r, is
```
number of reciprocal order-r factor pairs in gcd(H_r,Φ_r) ~ Binomial(k,2^(−(m−1))).
```
In particular the order-r nullity contribution takes 2m·j with the stated binomial mass. The distribution is with respect to natural density of primes; this is not an assertion about a particular finite sample. The hypothesis is verified below for r=7,23,31,47,71,73,89,127,151,191,223,233,431. For a finite family of DISTINCT such primes r, the corresponding events of order-r nonzero contribution are independent even when conditioning only on q≡7 mod8 (without imposing q≡1 mod each r).

## 1. Exact affine sign space

Let K=Q(ζ_r), u_j=1+ζ_r^j. Since j and −j differ only by a root-of-unity factor which is a square in K, consider one representative per ± pair. On each orbit of doubling, length m odd, the telescoping identity
```
Π_(i=0..m−1)(1+ζ_r^(2^i j))=(1−ζ_r^(2^m j))/(1−ζ_r^j)=1
```
gives a square-class relation. Thus unit classes span rank at most d−k. To get a real representative multiply u_j by ζ_r^{−j(r+1)/2}, a square because r is odd. Under embedding ζ_r→ζ_r^u its real value is (−1)^v·2cos(πv/r), with v=uj mod r. Its sign bit is exactly S_(u,j). A real element square in K must have signs all equal on real embeddings: if z² is real, conjugation sends z to ±z, and that sign is independent of the embedding. Thus mixed signatures obstruct squareness even after multiplication by a rational −1,2,−2. Under the rank hypothesis the unit classes have rank exactly d−k and are independent of both rational classes −1,2. The latter two are themselves independent since the unique quadratic subfield of K has discriminant ±r, not conductors4 or8. Kummer theory therefore supplies all 2^(d−k) unit-sign patterns on each chosen restriction to Q(ζ8), each equally represented among Galois elements. By Chebotarev, conjugacy-invariant statistics of those patterns have exactly their uniform-pattern natural densities.

In binary terms, H_r is reciprocal, h_0=1, and its coefficients on each doubling orbit of indices mod ±1 sum to1, because signs multiply to+1 and m is odd. These are k disjoint affine conditions, so the sign space has size 2^(d−k), exactly the Kummer count just proved. There are no additional constraints.

## 2. Finite-field Fourier factorization of the sign space

Since m odd, inversion is not a Frobenius power mod r. The polynomial Φ_r over F2 has 2k degree-m irreducible factors arranged in k reciprocal pairs. On any nonidentity r-th root ξ put f_j=1[χ(1−a^j)=−1] for j≠0 and f_0=0. As in Hardy, the doubling-difference identity gives
```
H_r(ξ)=f(ξ)+f(ξ^(2^−1 mod r)).
```
Second term is inverse binary Frobenius of the first; hence H_r(ξ) has trace zero in F_(2^m). Reciprocity ties the value in the inverse factor to the same evaluation (with fixed field identification). The CRT evaluation map on reciprocal H_r with h_0=1 is injective, since H_r(1)=1 and all other Fourier values determine the polynomial. Its target is the product of k trace-zero m-dimensional-field hyperplanes, size (2^(m−1))^k=2^(d−k). Since the sign space has this same cardinality, the map is bijective. Therefore those k field values are independent uniform on their trace-zero subgroups. The vanishing probability for each reciprocal pair is 2^(−(m−1)), proving the binomial law. Event counts by number of pairs are invariant under conjugation, so they are legitimate rational-prime Chebotarev statistics, regardless of how the primitive root at a prime is chosen.

## 3. Independence across distinct r

For any finite set of distinct r satisfying the signature condition, the cyclotomic compositum K*=Q(ζ_product r) has embeddings independent in each prime conductor. Real representatives from a fixed r have sign functions depending only on that coordinate. A sum of such sign functions is constant iff each function is constant, by varying one coordinate at a time. Hence the unit-class ranks add modulo constants in K*, and their Kummer classes remain independent of −1,2: mixed signs again obstruct squares and the rational quadratic subfields of a cyclotomic field of odd conductor cannot be Q(i), Q(√2), Q(√−2). Thus on primes split in all relevant K_r and ≡7 mod8, the unit sign registers are independent. Splitting conditions themselves have product densities by CRT.

For any subset of the family, apply the same argument just to that subset. Conditional on q≡7 mod8, the intersection of their nonzero defect events has density product of
```
(1/(r−1)) [1−(1−2^(−(m−1)))^k].
```
This is exactly the criterion for mutual independence of the event indicators in the limiting prime distribution. No claim about independence in short intervals is implied by Chebotarev.

## 4. Explicit signature certificates and numerical examples

The rank hypothesis can be checked by this short exact elimination (the final constant row permits quotient by its span):
```js
function signRank(r){
 const d=(r-1)/2, xs=[];
 for(let j=1;j<=d;j++){
   let v=0n;
   for(let a=1;a<=d;a++){
     const t=a*j%r;
     if((t%2)^(+(t>r/2))) v|=1n<<BigInt(a-1);
   }
   xs.push(v);
 }
 xs.push((1n<<BigInt(d))-1n);
 const basis=new Map();
 for(let x of xs)while(x){
   const i=x.toString(2).length-1;
   if(!basis.has(i)){basis.set(i,x);break;}x^=basis.get(i);
 }
 let m=1,t=2%r;while(t!==1){m++;t=t*2%r;}
 return [r,m,d/m,basis.size-1,d-d/m];
}
for(const r of [7,23,31,47,71,73,89,127,151,191,223,233,431,239,337])
 console.log(signRank(r));
```
The first thirteen listed r have equal last two entries. The rank test fails at 239 and337 (r=239 rank115<118, r=337 rank154<160), so the proof gives no binomial law there; genuine circular-unit square classes beyond real signatures may still complete the register. This shows why blindly extrapolating full signature ranks is unsafe.

At r=31, m=5,k=3. The probabilities of order-31 defect dimension 0,10,20,30 are respectively (3375,675,45,1)/4096 among eligible primes. The observed q=15439 below20000 is exactly one reciprocal pair; among 16 eligible primes the sample is 15 zeros and one degree10. At r=127, m=7,k=9, independent pair probability1/64. At r=23, m=11,k=1, nonzero probability1/1024. At r=47, m=23,k=1, nonzero probability1/2^22. At r=7 we recover 1/4. These are exact density theorems rather than numerical echoes. The Mersenne pattern r=2^m−1 gives k=(2^(m−1)−1)/m when r prime, so the expected pair count is approximately 1/m: the rapidly increasing number of field axes is precisely offset by the vanishing cost for each trace-zero direction.

Roots: [odd-cycle reciprocal-field Burnside](https://github.com/eliottcassidy2000/math/commit/52ad5d49f7aa3ba821cbdff5b5e5ebbd6be97521) separates reciprocal primary components; [mixed odd-cycle Ferrers synchronization](https://github.com/eliottcassidy2000/math/commit/8629a2464f7fa3702dacef41a8b3c0e691db134b) uses physical component heights rather than aggregate count; [two-lattice mixed Smith register](https://github.com/eliottcassidy2000/abstract-structures/commit/d06f1b807dee7b1d3e081d47690a6888fd91d365) enforces exact common-input compatibility, here realized as a trace-zero Cartesian product. This proves a genuine Frobenius-density theorem for finite tournament masks. The corresponding near-prime-gap phase cancellation needed by Andrica is not obtained from these global densities.
