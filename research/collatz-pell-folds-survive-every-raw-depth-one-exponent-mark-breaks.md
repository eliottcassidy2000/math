# One exceptional exponent class at depth two of a folded Pell read

The [reflections lift at every raw precision](https://github.com/eliottcassidy2000/math/blob/4bf209cf7f074fdd1bcb9513b14e65bd91b395f6/research/collatz-folded-pell-relay-centers-lift-but-no-fixed-integer-alias.md). An additional, different mark gives a sharp mixed read: **raw B mod p² plus e mod p** recovers the 37643 digit on all but exactly one exponent class of each folding coarse ray.

Let o be the unit order mod p and K the step of the coarse exponent ray, with p∤K. Write ρ=(6−√6)/(6+√6), U^d≡±ρ mod p, and choose the sign compatible with the coarse ray. When U^o=(1,pβ) modulo p² with β a unit, and ±ρ/U^d=(1,pγ), its reflection exponent at depth two is D=d+o·(γ/β mod p). At later depths there is likewise a unique lift. The norm-one kernel grows by p at each step. The reflected exponent e'≡D−e (mod op) remains compatible with the coarse ray because p∤K and the first-digit reflection was available.

A distinct-37643-digit collision modulo p cannot have X=0 or Y=0 in norm-30 coordinates: a zero coordinate would make the reflection an overall sign, which preserves the odd-order digit. Consequently both coordinates are units at a candidate collision. At depth two, equality of their squares forces one of the same two signs on each coordinate, since the other factor in a difference of squares is a unit. Thus the only possible distinct-digit partner lies on the lifted reflection. If both candidates must satisfy e≡e'≡u mod p, it survives **iff 2u≡D mod p**. The two choices of conjugation sign, when present, have the same D mod p, since the sign shift is op/2. CRT gives every u on the fixed coarse ray. In the exceptional class, noncentral 37643 digits genuinely retain partners; in every other class the mixed reader is injective on the target digit.

| folded prime p | D mod p | exceptional u |
|---:|---:|---:|
| 225859 | 1650 | 825 |
| 752861 | 106182 | 53091 |
| 2032721 | 1676024 | 838012 |

For comparison, the [two-prime bank](https://github.com/eliottcassidy2000/math/blob/e3a8aea67bc5ae8a3550da2c5c0149e6e59e2b0a/research/collatz-pell-two-folded-relays-unfold-37643-digit.md) uses no exponent mark, while the [all-precision shifted read](https://github.com/eliottcassidy2000/math/blob/3745925df38dda58368eeb117252f09bcaa0bd6f/research/collatz-pell-folded-relay-all-precision-two-shift-fault-budget.md) uses a second evaluation. Here the extra datum is an exponent coordinate, not finer precision of the seed. That is the distinction between an observation and a comparison mark in the [uniformizer depth ladder](https://github.com/eliottcassidy2000/absolute-shtuka/blob/df79e8e81e058cf6ee21ccfdb6051265559e3dff/sources/project03-dyadic-quadratic-uniformizer-depth-object-arrow-ladder.md), not a claim of cross-prime transport.

```js

const output=console.log;
const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}

for(const [p,o,d] of [[225859n,75286n,67822n],[752861n,752860n,581174n],[2032721n,2032722n,1443527n]]){
 const m=p*p,rho=mul([6n,-1n],[6n,-1n],m).map(x=>mod(x*pow(30n,p*(p-1n)-1n,m),m));
 const [u,v]=pw(o,m),[a,b]=mul(rho,pw(o*p-d,m),m);if(u!==1n||v%p||a!==1n||b%p||!v)throw Error("regularity");
 const t=mod(b/p*inv(v/p,p),p),h=d+o*t,D=mod(h,p),center=mod(D*inv(2n,p),p);
 if(pw(h,m).join()!==rho.join())throw Error("lift");
 output([p,o,d,v/p,b/p,t,h,D,center].map(String));
}

```
