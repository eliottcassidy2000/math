# At zero idle weight, even the translated heat law has a new alias

[Ramanujan's integer-bias theorem](https://github.com/eliottcassidy2000/math/blob/2b0de14ffb0b6237528283c97743cce511e58441/05-knowledge/results/ramanujan_biased_heat_all_integer_first_shell_inverse_20261212.md) separates every reduced mark at c≥2 and shows that at c=1 the first-shell product by itself can alias. At c=1 there is a stronger obstruction: **two distinct reduced signatures can have exactly the same entire translated two-coordinate heat law at every matched phase and every positive time**, even after addressing the parity obstruction. They can have the same growing filter, the same reduced conductor lcm, and the same fixed mass. This is a new alias of the boundary sampling law, not the earlier reduction of different unreduced sizes to identical marks.

## Doubling orbits collapse

At c=1 there is no idle step; put F(x,y)=(cos(2πx)+cos(2πy))/2. For odd conductor d, unit u and integer coordinates a,b, define
```
A_d(v) = |1+exp(2πi v/d)|²/4.
F(u a/d,u b/d)² = A_d(u(a+b)) A_d(u(a−b)).
```
The second identity is the cosine sum formula. Let O be an orbit of multiplication by 2 on units modulo signed equality, of length h. For a representative u and a coordinate j, write ζ=exp(2πi u j/d). Then
```
∏_(v∈O) A_d(vj) = 1  if d|j,
                   4^(−h) otherwise.
```
Indeed signed choices do not change A_d. When ζ≠1, multiply (1+ζ^(2^i))=(1−ζ^(2^(i+1)))/(1−ζ^(2^i)) for i from 0 through h−1. Since 2^h≡±1 modulo d, the telescoped quotient has absolute value one even in the negative case. If ζ=1 the answer is immediate. The notation O can mean any orbit of unit labels; all of them have the same length h, the order of 2 modulo signs.

If every phase of one orbit has the same **even** weight W, its whole two-variable factor is therefore independent of which orbit was chosen. On either diagonal argument j=a+b or a−b each contribution is 1 or 4^(−hW/2), according only to d|j. The even weight prevents loss of the signs of F from invalidating the conclusion.

## A physical pair, with the same total fixed mass

Use a growing family of blocks of size G=225=o(n) in total replaced-site density (the block size is fixed; their number tends to infinity sublinearly). For the two signatures take, respectively, the sets of divisor parameters
```
C₀={1,15,225,25},    C₁={3,45,5,75}.
```
For each h₀ in the chosen set, use exactly 2h₀ fixed blocks of size 17·225/h₀. Then each reduces to conductor 17 since gcd(17·225/h₀,225)=225/h₀, and each has the same even weight W=2·17·225. Its phase at matched inverse phase a is a h₀ modulo signs. The signed residues of C₀ mod17 are the doubling orbit {±1,±2,±4,±8}; those of C₁ are its coset by 3. Multiplying by the common phase a permutes the two orbits. Both portfolios are realizable by sparse replacements of regular tournaments, and are distinct even after reduction. The formula above makes every surviving Fourier weight equal, for all matched phases. Their fixed mass is 4W and their shared growing filter is 225.

## What “translated heat” means when the idle step vanishes

All site weights are odd and every step moves one of the two coordinates by an odd amount. As there are an odd number of sites, the sum of the target coordinates must be odd. In particular the raw literal return to (0,0) is zero at every even modulus in this boundary model. For the nontrivial local limit, take parity-compatible translating integer offsets whose rescaled values tend to the desired real offsets.

The two Fourier centers, zero and the half-period in both coordinates, pair exactly: because every site weight is odd, shifting both frequency coordinates by half a period negates every factor, and the product changes by −1. The Fourier translation phase at the half-center then cancels the first center for even targets and doubles it for odd targets. Apart from this pairing, the usual Gaussian domination of the bulk singleton factor applies: near zero the expansion of F gives the Gaussian, and near the half-center the paired term is identical. For a fixed odd growing size d', the near-zero rare factor can have modulus one only when both normalized coordinates are divisible by d'; an odd denominator rules out the negative extreme. Thus the growing lattice is still Gℤ² as in the idle-weight proof. This establishes equality of the nontrivial parity-compatible translated local limits, not just the forced zero at the origin. Omission of an active type costs at most 2·2^(-n) in this two-type law and does not change the scaled limit.

The exact cyclotomic replay checks all 289 residue-coordinate pairs modulo 17 already at weight two (raising to W/2 preserves equality). It is a comparison in Z[X]/Φ₁₇(X), not a floating-point heat trace. The residue proof supplies the full statement independently of the replay.

```js
const n=17, A=[1,2,4,8], B=[3,6,12,7], m=x=>((x%n)+n)%n;
function product(U,x,y){
 let a=Array(n).fill(0n);a[0]=1n;
 for(const u of U)for(let i=0;i<2;i++){
  const b=Array(n).fill(0n);
  for(const z of [u*x,-u*x,u*y,-u*y])for(let k=0;k<n;k++)b[m(k+z)]+=a[k];
  a=b;
 }
 return a;
}
let count=0;
for(let x=0;x<n;x++)for(let y=0;y<n;y++){
 const a=product(A,x,y),b=product(B,x,y),c=a[0]-b[0];
 if(a.some((t,j)=>t-b[j]!==c))throw Error("not equal mod Phi17");
 count++;
}
console.log(count);
```
