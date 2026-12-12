# Infinitely many all-prime norm-three marks at the 17-flip threshold

This extends the [single-prime Pell calculation and finite all-prime examples](https://github.com/eliottcassidy2000/math/commit/7af74d32302ca8b870a1d286e059cf8dbc70f9c1), the [moving-coordinate ladder](https://github.com/eliottcassidy2000/math/commit/c7ce53a65b593c081f97a4011e6d513f55609e42), and the [polarized quadratic comparison](https://github.com/eliottcassidy2000/math/commit/b8816c9fb430ac9de25e889e4cd8eb53d82869a9). The new issue is simultaneous generation at *every* prime, for infinitely many squarefree discriminants approaching the sharp threshold. No assertion is made about infinitely many squarefree Pell coefficients: the flip prime here stays fixed at 17.

For a prime a≡3 mod 5 define
```
c = 34a−38,    D = c²+1,    v = 76a−85,
k ≡ −(2a)^(-1) mod 17,     s = c+kD/17 .
```
Whenever D is squarefree, changing the slope from c to s flips exactly the ramified prime 17. In the new slope the element
```
x = ( a/√D, (v+√D)/(2√D) )
```
generates the comparison's marked Frobenius graph at every prime, has squared trace norm exactly 3, and a/√D → 1/34. Infinitely many such a exist, with density among all primes explicitly
```
(1/4) product_{ℓ ≡ 1 mod 4, ℓ ≠ 5,17} (1−2/[ℓ(ℓ−1)]) .
```

Hardy and Nemenyi independently obtained the infinite one-rung family in broader form. See [Hardy's squarefree-sieve proof](https://github.com/eliottcassidy2000/math/commit/7fb168eeb500db77463353348a0b337db39c17e9) and [Nemenyi's density comparison](https://github.com/eliottcassidy2000/math/commit/1e80c6a36d3208c1d62e5fcc1a9816985fbe86ac). The simultaneous exact rungs below add an all-prime realization on the same fields and the same two slopes.

## Verification of the moving mark

The fixed Pell identity is 38²+1=5·17². It gives 17|D, D/17≡−4a·38 mod 17 (in particular 17 does not divide D/17), and
```
v = (38c−1)/17,    v²+4a² = 5D,    v−2ac = −D/17.
```
Thus s≡−c mod 17 and s≡c at every other ramified prime, while v−2as≡0 mod D. The latter is precisely membership in the slope-s lattice, since √D vanishes in A/(√D). Taking the trace of the sum of the two squared coordinates gives (4a²+v²+D)/(2D)=3.

The sole rational prime dividing the first numerator a is inert: D≡5·17² mod a, and (5/a)=−1 by a≡3 mod 5. In particular it is not ramified. Thus the first numerator is a unit for all split and ramified tests. At a ramified prime the second numerator lies on the slope line and is nonzero because its first component is nonzero and the slope is a unit. At every inert prime the second numerator is a unit modulo that prime: it has coefficient one on the integral basis element (1+√D)/2, including at 2 if 2 is inert. This verifies every prime, not merely those in a fixed finite bank.

## Squarefreeness along prime a, with the residue restriction retained

The proof below gives the elementary quadratic sieve directly to keep the fixed residue class visible. The broader prime-input context and classical k≥d attribution to Uchiyama are in [Tomar, introduction](https://hexagonmath.org/pdf/2612.01221v2#page=2); no hypothesis of that preprint is used here.

There is no square factor from 2, 5 or 17 for prime a≡3 mod 5: c is even, D≡2 mod 5, and the 17-adic valuation computed above is one. For any other prime ℓ there are zero roots mod ℓ² if ℓ≡3 mod 4 and two roots if ℓ≡1 mod 4, because the linear map a↦34a−38 is invertible and square roots of −1 lift uniquely. Both roots are units because D at a=0 equals 5·17². For fixed cutoff Z, CRT and the prime number theorem in arithmetic progressions give exactly the finite product's relative density.

Write a≤X. The contribution of Z<ℓ≤(log X)^3 to failed squarefreeness is O(X/(Z log X)) by Brun–Titchmarsh on the two classes mod ℓ² and summing 1/φ(ℓ²). For (log X)^3<ℓ≤X^(9/10), count all integers a in those classes, giving O(X/(log X)^3 + X^(9/10)). For ℓ>X^(9/10), write c²−mℓ²=−1 with m≤O(X^(1/5)). A positive square m allows no solution with c>0. For each other m the positive real numbers c+ℓ√m range between 1 and O(X), and ratios of two successive such numbers are positive units of norm one in Z[√m]. Indeed the norm −1 solutions have inverses in the same order. A ratio greater than one has integer trace at least three, hence is at least (3+√5)/2. So there are O(log X) pairs per m, uniformly, and O(X^(1/5)log X) in this tail. The aggregate tail is negligible relative to π(X) as X then Z tends to infinity. All Euler factors are positive and their deficits sum to a finite value, proving the stated positive density.

## Any finite set of odd multiples can be synchronized in the same field

Fix any finite list of positive odd m coprime to 17. There is a positive-density subfamily of the primes a above on which all the marks
```
x_m = (ma/√D, (mv+√D)/(2√D))
```
generate at every prime, at the *same* changed slope s. Their first coordinates tend to m/34 and the exact least squared trace norm over the fixed first coordinate ma/√D is (5m²+1)/2 for every sufficiently large a in the subfamily.

For every odd prime q dividing some m, force q inert. At q=5 this already holds since D≡2 mod 5. For q different from 5 and 17, select a reduced residue class a mod q making c²+1 a nonsquare. Such a class exists: the number of c giving a nonsquare is (q−χ_q(−1))/2, at least two. Indeed sum_c χ_q(c²+1)=−1, by factoring y²−c²=1 and counting q−1 pairs, and the zero count is 1+χ_q(−1). Exactly one c corresponds to a=0, so a reduced class remains. CRT fixes the simultaneous choices in a reduced prime progression. The preceding squarefree sieve applies verbatim: the newly prescribed inert primes impose no square tests, and the other local factors are unchanged. This proves positive density.

On that family every prime dividing ma is inert, and the second sheet always has coefficient one in the integral quadratic basis. The linear congruence v≡2as mod D gives mv≡2mas as required, and the norm follows from v²+4a²=5D. For fixed ma the second numerator is necessarily (w+l√D)/2 with w≡mv mod D and w≡l mod 2. For large a, |mv|<D/2, and mv is odd. Within this congruence class w=mv uniquely minimizes |w|; any other choice has |w|≥D−|mv| and its squared norm grows like D, even if l can be zero. Hence w=mv and |l|=1 give the exact minimum, even without the prime conditions; our constructed minimum meets them all. This is not a claim about the minimum when the first coordinate is free to move at each rung. For example, a≡13 mod 15 gives the simultaneously attainable first three odd multiples m=1,3,5, with norms 3,23,63; the same field, slope, and inert-prime tests work for all three.

The first five prime parameters from this class are 3,13,23,43,53, with D=4097,163217,553537,2027777,3111697. There are 42 passing prime parameters below 1000; the replay checks the slope and norm identities on all of them. This result realizes a sharp moving-coordinate threshold inside an explicit polarized comparison family, not a global absolute-shtuka construction.

```js
function fac(n){let out=[];for(let p=2;p*p<=n;p++)if(n%p===0){let b=0;do{n/=p;b++;}while(n%p===0);out.push([p,b]);}if(n>1)out.push([n,1]);return out;}
let cands=0,out=[];
for(let a=3;a<1000;a+=5){
 if(a===17||fac(a).length!==1||fac(a)[0][1]!==1)continue;
 let c=34*a-38,D=c*c+1,v=76*a-85,F=fac(D);
 if(F.some(([p,e])=>e!==1))continue;
 const k=Array.from({length:17},(_,i)=>i).find(k=>(1+2*a*k)%17===0);
 let s=c+k*D/17;
 if(v*v+4*a*a!==5*D||(v-2*a*s)%D||!F.every(([p])=>(s-c*(p===17?-1:1))%p===0)||D%a===0)
  throw Error(a);
 cands++;if(out.length<5)out.push({a,D,c,s,v,factors:F.map(([p])=>p)});
}return {cands,out};
```
