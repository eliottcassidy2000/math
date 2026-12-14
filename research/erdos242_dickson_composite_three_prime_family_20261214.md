# Dickson gives a density-one family of composite least residuals 3q

The [prime-residual pattern lift](https://github.com/eliottcassidy2000/math/commit/dd1030a680d894813821f0f45be1d83ac827edc8) gives a seed-free family for prime offsets and a separate lift for composite offsets with known witnesses. Here is a **seed-free composite family**. The conclusion is conditional on Dickson's prime-tuple conjecture; the local admissibility and displayed decomposition are unconditional.

Let q≥13 be prime with q≡1 mod 4, let m=3q, and put F=(m+1)/4. Suppose F has a prime divisor l≡2 mod 3. Then under Dickson, infinitely many primes P≡1 mod 840 have **least residual exactly m**, where the first denominator at residual a is (P+a)/4. In particular this applies to **every q≡5 mod 8** in the range, by l=2. It applies to a relative density-one set of primes q≡1 mod 4. Examples of eligible composite least residuals include 39, 87, 111, 159, 183 and 219.

## Construction

Choose the least such l. Since F≡1 mod 3, the negative-sign factors modulo 3 occur with even total multiplicity, so l²≤F. Consequently 4l≤4sqrt(F)<q for q≥13. Put
```
L = lcm(840, m+1, {a(a+1) : a=3,7,...,m−4}).
```
This L is prime to q. Indeed the first positive multiple of q congruent to 3 mod 4 is 3q, and the first positive multiple of q congruent to 0 mod 4 is 4q; neither is hit by a lower a or a+1. Also q∤840(m+1).

Write P=1+L n and choose n=n₀+qt with n₀ satisfying P≡−4l mod q. Then P≡−4l mod m, because P≡1 mod 3 and −4l≡1 mod 3. For each lower residual a impose primality of
```
T_a = 1 + L n/(a+1).
```
The lower denominator is ((a+1)/4)·T_a. The factors of (a+1)/4 are Jacobi-positive modulo a, by the [input-character identity](https://github.com/eliottcassidy2000/math/commit/7f24c36c6fec417f1b24d67fd18cd817b3d08a92) applied at input 1. A prime T_a has residue 1 modulo a by construction. Hence that row fails both quotient tests: both −1 and −P have negative Jacobi sign modulo a and all divisor ratios have positive sign.

The affine tuple of P and the lower T_a is admissible. At any testing prime other than q choose t such that n≡0, making every form 1. At q, P≡−4l≠0 and T_a≡(a−4l)/(a+1). The only integers in [1,3q) congruent to 4l mod q are 4l+jq for j=0,1,2; none is 3 mod 4. Thus none of these forms vanishes modulo q. Their affine roots are different (in the n-variable they are −1/L and −(a+1)/L), and their slopes are positive. Dickson applies.

At m, set T=(P+m)/(m+1), an integer because L is divisible by m+1. Here x=F T and K=(P F+l)/m is an integer, since 4F≡1 mod m. A literal solution is
```
x = F T,   y = T K,   z = (P F/l) y.
```
It gives 4/P=1/x+1/y+1/z, with x≤y≤z for P sufficiently large. Equivalently −P≡4l≡l/F modulo m is a known divisor ratio. All smaller residuals are among the failed a, so this is the least one.

## Why the eligible q have relative density one

For each fixed odd prime l≡2 mod 3, the condition l|F forbids one unit class in q modulo l when testing *ineligibility*: q≡−1/3 mod l. For any finite list of these l, apply CRT and the prime number theorem in fixed arithmetic progressions. The relative upper density of q≡1 mod 4 for which no such l divides F is bounded by the product of (1−1/(l−1)) over that list. The reciprocal prime sum in the progression 2 mod 3 diverges, so these products tend to zero as the finite list increases. This density statement about q does not require Dickson. The infinitude of prime P for each eligible q does.

Structurally q is a new coordinate appearing for the first time at the composite residual 3q, even though its factor 3 has already been fixed by the hard progression. The ratio l/F lets the new and old CRT coordinates agree, and the marked rejection class 4l avoids every lower affine root. Compare [root locality in the finite-bank blind phase](https://github.com/eliottcassidy2000/math/commit/b681b88fcd74c58e1da0bbedf037f15234374fe9) and the archive's [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md). This gives infinitely many possible least residual values conditional on Dickson, not an input with no successful denominator.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(x,m)=>(x%m+m)%m;
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
const out=[];
for(let q=13;q<=10007;q+=4)if(prime(q)){
 const M=3*q,F=(M+1)/4;let d=2;
 while(d<=F&&(d%3!==2||F%d||!prime(d)))d++;
 if(d>F)continue;
 if(4*d>=q||d%3!==2||F%d!==0)throw Error([q,d]);
 for(let a=3;a<M;a+=4)if(a%q===0||(a+1)%q===0||mod(a-4*d,q)===0)throw Error([q,d,a]);
 if(out.length<6)out.push([q,M,F,d]);
}
if(JSON.stringify(out)!==JSON.stringify([[13,39,10,2],[29,87,22,2],[37,111,28,2],[53,159,40,2],[61,183,46,2],[73,219,55,5]]))throw Error(out);
for(const [q,M,F,d] of out){
 const Q=BigInt(q), m=BigInt(M), f=BigInt(F), a=BigInt(d);
 const L=Array.from({length:(M-3)/4},(_,i)=>BigInt(3+4*i)).reduce((v,j)=>v/gcd(v,j*(j+1n))*j*(j+1n),840n*(m+1n));
 if(gcd(L,Q)!==1n)throw Error("fresh");
 let n=0n;while((1n+L*n+4n*a)%Q)n++;
 const P=1n+L*(n+Q), X=(P+m)/4n;
 if((P+4n*a)%m||X%f||(P*f+a)%m)throw Error("target");
 const Y=X/f*((P*f+a)/m), Z=P*f/a*Y;
 if(Y<X||Z<Y||4n*X*Y*Z!==P*(Y*Z+X*Z+X*Y))throw Error("fraction");
}
console.log(out);
```
