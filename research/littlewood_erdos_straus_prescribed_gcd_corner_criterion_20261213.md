# Prescribing the common gcd sends the Erdős–Straus walk to cube corners

Fix an odd prime p, a p-free denominator x>p/4, m=4x−p>1, and a desired gcd D|x. Write X=x/D. Then gcd(m,pX)=1. This refines the [two-target factor graph](https://github.com/eliottcassidy2000/math/commit/7c1d263d0f94a2a0ed6aee2bfe2bbb392b894d49) by keeping the **exact** gcd of the three denominators.

**Criterion.** A completion whose three denominators have gcd exactly D exists in the indicated type exactly when there is a unitary divisor w of X (w|X and gcd(w,X/w)=1) satisfying
```
Type I  (two multiples of p):  w² ≡ −X       (mod m);
Type II (one multiple of p):   w² ≡ −pX      (mod m).
```
The second local square condition is independent of the prime residue: since p≡4DX mod m, −pX is a square unit iff −D is a square unit mod m. The first is a square unit iff pD is a square unit mod m. These are local necessary conditions; they need not supply a unitary divisor at an individual p.

## Why integrality leaves the box but primitivity keeps only the corners

After dividing all denominators by D in the parametrization, the two standard divisor tests apply with X. For b|X² the reconstructions are:
```
I:   x,  pD (b+X)/m,  pD (X²/b+X)/m;
II:  x,   D (b+pX)/m, pD (pX²/b+X)/m.
```
In type I require b≡−X, and in type II require b≡−pX. These give the second congruence automatically since all displayed multipliers of X are units modulo m. Direct substitution proves the identities; the classical hyperbola factorization gives all completions of these indicated types.

For a prime ell^e exactly dividing X, let f be its exponent in b (0≤f≤2e). Since ell divides neither p nor m, ell divides **both** normalized remaining denominators exactly when 0<f<2e: then both b and X²/b are multiples of ell; at either endpoint one is a unit and the other isn't. The normalized triple has gcd one exactly when every exponent f is an endpoint. This is precisely b=w² for a unitary w. In the exponent geometry it is a corner of the full divisor box, not just any reachable vertex. There is no requirement that the three denominators be distinct.

## A density-one converse at a prescribed center and gcd

Fix m≡3 mod 4 and D coprime to m. Restrict p to a **fixed reduced class modulo 4Dm** in which x=(p+m)/4 is an integer multiple of D. Then X mod m and p mod m are fixed. If the indicated local target is not a square unit, there are no completions of that type at this center with gcd D. If it is a square unit, a density-one subset of primes in this class has a completion with exactly that gcd.

Choose a square root a of the target modulo m. A prime ell≡a mod m that divides X to exponent exactly one is a unitary divisor. For each fixed such ell coprime to 4Dm, a fraction 1/ell of the reduced prime classes modulo ell² satisfy ell∥X: the condition ell|X is p≡−m mod ell, and one of its ell lifts modulo ell² is excluded. The surviving ell−1 lifts are all reduced. Thus, by CRT and the prime number theorem in fixed progressions, the relative density avoiding all ell in a finite bank is Π(1−1/ell). The sum of reciprocals of primes in the root's reduced class diverges, so this product tends to zero. Finite lists of compatible centers or gcd conditions can be enforced simultaneously by a finite union of exceptional sets. This says nothing about the last exceptional primes.

For p=61, x=18, m=11: with D=1, type I takes w=2 and gives (18,122,549); with D=2, type II takes w=1 and gives (18,100,54900). The first of these types with D=1 is permitted; the second with D=1 is forbidden by −1 mod 11. As a contrast, at p=13, x=5, m=7, D=1 the type I residue −5=2 mod 7 is a square, but neither unitary divisor 1 or 5 squares to it. The local square test really is only a density-one converse.

The following finite check compares the corner test with all divisor-box completions and their actual gcd, then verifies the fraction identities. At p≤1000 and m≤55 it checks 6,244 parameter rows; the square test alone passes without an actual corner hit in 1,653 type I rows and 1,458 type II rows.

```js
function verify(N,M){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const mod=(x,m)=>(x%m+m)%m;
 const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(a=>p%a);
 let rows=0,hits=[0,0],localMiss=[0,0];
 for(let p=5;p<=N;p+=4)if(prime(p))for(let m=3;m<=M;m+=4){
  const x=(p+m)/4;if(x>=p)continue;
  for(let D=1;D<=x;D++)if(x%D===0){
   const X=x/D,t=[mod(-X,m),mod(-p*X,m)];rows++;
   for(let type=0;type<2;type++){
    const predicted=[],observed=[];
    for(let w=1;w<=X;w++)if(X%w===0&&gcd(w,X/w)===1&&w*w%m===t[type])predicted.push(w*w);
    for(let b=1;b<=X*X;b++)if(X*X%b===0&&b%m===t[type]){
      const Y=type?(b+p*X)/m:(b+X)/m, Z=type?(p*X*X/b+X)/m:(X*X/b+X)/m;
      const yy=D*Y*(type?1:p),zz=p*D*Z;
      if(4*x*yy*zz!==p*(x*yy+x*zz+yy*zz))throw Error("Egyptian identity");
      if(gcd(x,gcd(yy,zz))===D)observed.push(b);
    }
    if(predicted.join()!==observed.join())throw Error("corner");
    if(predicted.length)hits[type]++; else if(Array.from({length:m},(_,v)=>v*v%m).includes(t[type]))localMiss[type]++;
   }
  }
 }
 return {rows,hits,localMiss};
}
console.log(verify(1000,55));
```
