# Two-place order-13 unit lock for shifted Mersenne coefficients with actual dyadic hits

22 December 2026. An infinite positive-basin theorem extending the b=385 closure of Hardy and Erdős, and complementary to Riemann's b=2^m-1 unit theorem.

**Theorem.** Let m>=9 be odd with m=7,9,31,49 mod52 and b=2^m-127. Every positive integer solution
    P_b(s)=64s³+64s²+bs-1=2^k
satisfies s=1 mod159 and k=m mod52. In particular every such solution makes BOTH proper Vieta divisor candidates divisible by 3. Thus all positive Vieta basins of D_b(T)=T⁴+8T³+bT²-8T+1 are harmless for Fermat primality, even though s=1,k=m is an actual dyadic solution for every coefficient in the family. The negative basins are NOT excluded for all these coefficients. For b=385 (m=9) there are no negative basins, so gcd(D_385(2^(n-1)),F_n)=1 for every n>=2.

Unlike the scalar prime-safe phase wheel, this proof constrains the actual dyadic cubic solutions themselves. It uses only the primes 3 and 53, and no computation of a fundamental unit or ideal class group.

## Global unit and common phase

Put f(X)=X³+8X²+bX-8, with θ its unique real root (0,1). The derivative is strictly positive since b>=385. The only real root is not an integer, so the monic cubic is irreducible. Its field has signature (1,1). Modulo 2, X is a simple root and the other factor has constant unit, so over Q_2 there is a degree-one prime P where θ is even, and θ is a unit at every other prime over 2. Since Norm θ=8 its ideal is P³.

For any hypothetical solution, α=8s−θ has norm 2^(k+3) with positive real embedding. At all the other primes over2, α is a unit. Hence η=α³/θ^(k+3) has trivial principal ideal, so it is a positive global algebraic unit. Likewise the actual s=1 solution provides the positive unit
    U_m=(8−θ)³/θ^(m+3).
The proof uses this exact unit even when P itself might not be principal.

At 3 we have b=1 mod3, and f=X³+2X²+X+1 is irreducible, giving one residue field F_27. The residue ζ of θ has order26, ζ² has order13, and (8−ζ)=ζ^6, since ζ³=ζ²+2ζ+2 and direct reduction gives ζ^6=2−ζ. More explicitly one may avoid the last identity and simply compute U_m from its displayed formula. In fact U_9=(8−ζ)³/ζ^12=ζ^6 and log_(ζ²) U_m=(15−m)/2 mod13 for odd m, as direct reduction verifies. This residue is nontrivial at every listed m class. The unit is consequently not a thirteenth power of a positive unit.

Dirichlet's unit theorem makes the positive unit group infinite cyclic. Write U_m=ε^d and η=ε^e, where gcd(d,13)=1 from the actual residue of U_m at3. There is therefore a common exponent j=e d^-1 mod13 such that in F27 the equality η=U_m^j holds in the norm-one residue group (order13), and in every split F53 residue field η^4=(U_m^4)^j. The same j must be used at every place. This follows just from the order-13 projection; it invokes no knowledge of d or the fundamental ε.

## Exact two-place residue filter

At 53, ord_53(2)=52 and f has the following distinct roots in the four successful classes:
```
m mod52   b mod53    roots
7          1        9,10,26
9          14       16,33,49
31         0        25,31,42
49         52       1,45,52
```
For s3 in F3 and k in Z/52, first require P_b(s3)=2^k mod3. Compute η in F27 and solve its order13 log j against U_m. Then for every s53 in F53 with P_b(s53)=2^k mod53, require the same character at ALL three split roots r:
    [(8s53−r)^3 r^(-k-3)]^4 = [(8−r)^3 r^(-m-3)]^(4j) mod53.
The exact surviving triples (s3,k,s53) are, respectively, (1,7,1),(1,9,1),(1,31,1),(1,49,1). Thus s=1 mod159 and k=m mod52. No primality test is used in this character filter. In particular it excludes s=0 and2 mod3 directly, even though both the actual integer root and other local roots can pass scalar polynomial-image tests.

Standalone replay (all arithmetic small and exact):
```js
const mod=(x,p)=>(x%p+p)%p;
function pow(a,k,p){let z=1;while(k){if(k%2)z=z*a%p;a=a*a%p;k=Math.floor(k/2)}return z}
function mul(a,b){let c=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]=mod(c[i+j]+a[i]*b[j],3);for(let i=4;i>=3;i--){c[i-1]=mod(c[i-1]-8*c[i],3);c[i-2]=mod(c[i-2]-c[i],3);c[i-3]=mod(c[i-3]+8*c[i],3)}return c.slice(0,3)}
function pp(a,n){let z=[1,0,0];while(n){if(n%2)z=mul(z,a);a=mul(a,a);n=Math.floor(n/2)}return z}
let th=[0,1,0],V=pp(th,2),log=new Map(Array.from({length:13},(_,i)=>[pp(V,i).join(),i]));
function jbase(s,k){return log.get(mul(pp([mod(8*s,3),2,0],3),pp(th,mod(-k-3,26))).join())}
for(let m of [7,9,31,49]){
 let d=jbase(1,m);if(!d)throw Error("unit");
 let b=mod(pow(2,m,53)-127,53);
 let R=Array.from({length:53},(_,r)=>r).filter(r=>mod(r*r*r+8*r*r+b*r-8,53)===0);
 let C=R.map(r=>pow(pow(mod(8-r,53),3,53)*pow(r,mod(-m-3,52),53)%53,4,53));
 let out=[];
 for(let s3=0;s3<3;s3++)for(let k=0;k<52;k++){
  if(mod(s3**3+s3*s3+s3-1,3)!==2**(k%2)%3)continue;
  let j=jbase(s3,k)*pow(d,11,13)%13,X=pow(2,k,53);
  for(let s=0;s<53;s++)if(mod(64*s*s*s+64*s*s+b*s-1,53)===X&&R.every((r,i)=>pow(pow(mod(8*s-r,53),3,53)*pow(r,mod(-k-3,52),53)%53,4,53)===pow(C[i],j,53)))out.push([s3,k,s]);
 }
 if(JSON.stringify(out)!==JSON.stringify([[1,m,1]]))throw Error("phase");
 console.log(m,b,R,out);
}
```
In the m=9 case this gives a stronger statement than the finite catalogue's 41-prime wheel. Over all odd exponent classes mod52, exactly these four classes had the single surviving triple under this particular 3/53 linear-root filter; other classes may be resolved using other fields or residue places.

## Prime factors and the finite catalogue

Use the positive Vieta reduction proved in the affine Vieta–Lucas note: at axis s, I=b+64s(s+1); the only possible proper dyadic x is Is−1, its two neighbors s and Ix−s−1. Since s=1 mod3, b=1 mod3, I=0 mod3, x=2 mod3, both neighbors are 1 mod3. Thus 1+64xy=0 mod3 for both. Whole quartic candidates at x=s are also 0 mod3. Every candidate is >3, so no prime factor of a Fermat number can come from this positive basin.

For b385, a negative terminal would require h<=5 and I=385−64h>=65. The necessary terminal inequality (I−2)y²−2y<=h is impossible for y>=1. For n=2,3 direct D_b values are 1605,6897, both coprime to F_n. Therefore the lane really is closed at every n>=2. This independently reinforces the team closure of every coefficient b=1 mod3, 7<=b<=1024 beyond the already recorded exceptions. The four infinite congruence families are the additional claim, not that finite closure itself.

Three earlier archive routes:
- [October Fibonacci fan least-complexity Mersenne realizations](https://github.com/eliottcassidy2000/math/commit/416b090462533bf38be296e20500124e8f475a2a): 511=2^9−1 has exactly the two converse least-feedback-arc strong fan classes in the finite inventory. Here the exponent 9 instead marks the shifted coefficient 385; both use the retained exponent, not a claim identifying the fields with the fans.
- [October degree-192 golden pure-axis unit theorem THM-4668](https://github.com/eliottcassidy2000/math/commit/7af0b145fe267380395fbd53860516ee8814ae91): a norm constraint forces the actual unit into one direction, not independent coordinates. Our one genuine global unit phase likewise survives at every residue place.
- [October half-centred grid ideal class and cubic-character THM-4825/4826](https://github.com/eliottcassidy2000/math/commit/a29feb4ac6e6337f7ad87ccbd93c892b10630fef): different grids encode an actual ideal-class mark; here retaining P³ and cubing the numerator avoids wrongly assuming P principal. The order13 character on split residues provides the further global synchronization.

No conclusion about the exact number of Fermat primes follows.
