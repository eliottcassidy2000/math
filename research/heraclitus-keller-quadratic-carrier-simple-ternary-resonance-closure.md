# The missing 3-adic unit case in the quadratic period carrier

2026-12-22. Extend [Weil's prime-power Cartier closure](https://github.com/eliottcassidy2000/math/blob/71b4962b4a79cfb2c28b66331f4596a77173546c/research/weil-keller-quadratic-carrier-prime-power-cartier-grade-closure.md), [the quadratic carrier classification](https://github.com/eliottcassidy2000/math/blob/a8d0e027a05a29ef1f4e0743d5fd9923c9de8d20/research/heraclitus-keller-quadratic-period-grade-unique-double-degree-window.md), and Hardy's unfactored resonance correction. The missing case p=3, v_3(n)=1, A=H_n(1) a 3-adic unit is also completely forced. The reason is a *second root of the resonance equation away from both Möbius poles*, not a higher multiplicity at the bad pole.

**Theorem.** For every odd n≥5, define G(n) as the product of the full prime powers p^a||n with p∤binom(n−1,(n−1)/2). Every extra grade j∈I(H_n), j≠2, is divisible by G(n). No p=3, a=1 exception is needed. In particular G(n)=n implies the exact full spectrum I(H_n)={2}. This closes seven additional composite degrees through 501, namely 21,57,75,183,219,237,489. Within odd n=5,...,10001 it adds 37 fully closed degrees and strengthens the forced divisor at 26 others. No assertion that all n satisfy G(n)=n.

## 1. Recall the actual equation, over the correct chart

H_n is the polynomial part of (w²−1)^(n/2). Set A=H_n(1), R=H_n'/n. Then (w²−1)R=wH_n−A and A=(-1)^((n−1)/2) binom(n−1,(n−1)/2)/4^((n−1)/2). Weil proves that for each p^a||n with p∤A, any j with 0<v_p(j)<a is impossible. Unit grades at p≥5, or p=3 and a≥2, are exactly j=2. It remains to exclude extra grades prime to 3 when n=3m, 3∤m and 3∤A. Since n≥5, m>1.

The Laurent criterion gives a rational candidate. Choose F primitive over Z_(3) and nonzero c in Z_(3) satisfying
```
H_n F'−j R F=c.
```
After multiplication by w²−1, the exact equation is
```
H_n[(w²−1)F'−jwF]+jAF=c(w²−1).
```
In characteristic 3 put t=w³, d=j mod3. The operator is d Abar I+B(t)L_d with L_d=(w²−1)∂−dw.

## 2. The extra root exists

The formal square-root series (1−z)^(m/2) has dyadic denominators. Cubing in characteristic3 and taking the polynomial part at infinity commutes: omitted strictly negative powers stay strictly negative. Hence H_n(w) mod3 = H_m(w³) mod3. So B(t)=H_m(t) mod3, monic odd of degree m, with B(±1)=±Abar.

For all odd m, the identity (w²−1)R_m=wH_m−A_m, R_m=H_m'/m, has dyadic coefficients. Differentiate once and evaluate at w=-1:
```
(2−m) R_m(-1)=A_m.
```
Since m, A_m=A mod3 are units, m cannot be 2 mod3, and therefore m=1 mod3 and B'(-1)=m R_m(-1) is nonzero. Thus t=-1 is a SIMPLE root of B(t)+Abar. Degree m>1 implies at least one other root τ over the algebraic closure. It is neither -1 nor +1 (B(1)+Abar=2Abar≠0). Nor can it be 0 since B(0)=0. This is the root that the old argument was missing. The multiplicity at -1 is only one, so attempting to use the old higher-power pole argument there would not suffice.

## 3. Both unit-grade steps work at τ

On the 3-dimensional F_3(t) vector space F_3(w), the determinant of the operator is nonzero at t=0 because B(0)=0 and d Abar≠0. Primitivity forces cbar≠0. Switch to v=(w+1)/(w−1) and divide by (w−1)^d. In the basis 1,v,v² the operator is diagonal, multipliers d Abar+B(t)(d−2r), r=0,1,2. At t=τ all denominators involved in the base-change coordinates are units, and coefficients of a polynomial F divided by (w−1)^d in this basis are regular. For example, v³=(t+1)/(t−1) and the change of basis can be performed over the localized free rank-three algebra; 1−v is invertible since (1−v)^3=1−v³≠0.

If d=1, the r=0 multiplier is Abar+B(t), zero at τ. The right side after dividing is a nonzero scalar multiple of v/(1−v), whose residue-zero coefficient in this basis is v³/(1−v³). At τ it is nonzero. Contradiction.

If d=2 and j≠2, let j−2=3^s h, s≥1, h a 3-adic unit. Put F0=c(w²−1)/(jA). Because the reduced operator is injective, the exact residual equation forces F−F0 divisible by 3^s (divide stepwise, reduce, repeat). Then Z=(F−F0)/3^s solves
```
(2Abar+B(t)L_2)Z=h [c/(jA)]bar B(t) w(w²−1).
```
In the same v chart the r=0 multiplier is 2(Abar+B(t)), zero at τ. The right side is a unit multiple of v w; its residue-zero coefficient is −2v³/(1−v³), since w=−(1+v)/(1−v). That is nonzero at τ. Again contradiction. Thus the sole unit grade is exactly j=2.

Combined with the previous prime-power arguments, every possible extra grade has all good full prime powers. Grades divisible by n are forbidden by the original unique Laurent candidate criterion. This proves the theorem.

## 4. Consequences for the arbitrary-amplitude image

Keep Neményi's amplitude gcd d0=gcd(n,all root multiplicities of A(x)). Write n=G B with gcd(G,B)=1. If j is an extra grade, G|j. The descent condition n|d0 j then requires B|d0 (j/G). In particular when gcd(d0,B)=1, n|j would follow, so **no extra grade can descend**. Grade2 descends only for d0=n (n odd). Thus even when some bad primes survive in the period search, every amplitude whose multiplicities share no bad prime factor with n has zero x-only image unless the already-closed fully good case permits the single grade2 direction. This is an exact scope distinction; the absence of a descent for one amplitude is not an all-degree classification.

## 5. Replay
Digit sieve plus actual H_n=H_m(w³) and simple-root checks through n=1001. The raw 5,820 coefficient checks are exact in F3; 15 n values in this range meet the previously excluded unit-3 condition. All 37 new fully closed degrees through 10001 are
21,57,75,183,219,237,489,507,543,669,723,1461,1515,1623,1641,2019,2127,2163,2181,4377,4449,4593,4863,4881,5043,5079,5097,5853,5889,5907,5997,6051,6339,6393,6483,6537,6555.
```js
function fac(n){let out=[];for(let p=3;p<=n;p+=2){if(n%p)continue;let a=0,P=1;while(n%p===0){n/=p;a++;P*=p}out.push([p,a,P])}return out}
function unit(n,p){let m=(n-1)/2;while(m){if(m%p>(p-1)/2)return false;m=Math.floor(m/p)}return true}
let old=[],extra=[],partials=[];
for(let n=5;n<=10001;n+=2){let G=1,G0=1;for(let [p,a,P] of fac(n))if(unit(n,p)){G*=P;if(p!==3||a>=2)G0*=P}if(G0===n)old.push(n);else if(G===n)extra.push(n);else if(G!==G0)partials.push([n,G0,G]);}
let gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a};
function coeff(n){let H=Array(n+1).fill(0),a=1n,b=1n;H[n]=1;for(let k=1;k<=(n-1)/2;k++){a*=BigInt(2*k-2-n);b*=BigInt(2*k);let g=gcd(a,b);a/=g;b/=g;if(b%3n===0n)throw Error("bad denom");H[n-2*k]=Number((a%3n*(b%3n)+9n)%3n)}return H}
let tests=0,checks=[];
for(let n=15;n<=1001;n+=6)if(n%9!==0&&unit(n,3)){let m=n/3,H=coeff(n),B=coeff(m);for(let i=0;i<=n;i++){if(H[i]!==((i%3===0)?B[i/3]:0))throw Error("frobenius");tests++}let A=B.reduce((s,x)=>s+x,0)%3;let deriv=B.reduce((s,x,i)=>s+x*i*(i%2?1:-1),0)%3;if(!A||!deriv||m%3!==1)throw Error("root simple");checks.push(n)}
return{old:old.length,extra,partialCount:partials.length,firstPartial:partials.slice(0,10),tests,checks};
```

Three fresh older mechanisms:
* [Ternary Lucas two-omission frontier](https://github.com/eliottcassidy2000/math/commit/5391a35ac8a4a621cd0a7eebaf8fd9a2775dec60) distinguishes actual ternary digit support from coarse counting; here Kummer's no-carry condition is exactly the unit check and we keep the full 3-adic place.
* [Exceptional cross-sign root threshold](https://github.com/eliottcassidy2000/math/commit/a0249c43dd1d0339e828bef311a3baa7afed5200) separates the first root and its derivative from subsequent collisions. Here the simple root at the bad chart guarantees another root in the good chart, with no real-order assertion imported.
* [Square-sum leading ternary carry height](https://github.com/eliottcassidy2000/math/commit/bdea59ad26b9c4a5bcf914eca638f7ee4d8b0a8b) shows why a local digit pass must be coupled to a global constraint; here the actual resonance root, regularity and degree enforce what a residue test alone cannot.

Scope: exact extension of the fixed quadratic carrier period sieve, not arbitrary planar Jacobian and not a solution of Fermat or Collatz.
