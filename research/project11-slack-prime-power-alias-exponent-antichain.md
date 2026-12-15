# Which prime-power exponents can ever fool the calibrated packet bank?

The [first-prime-power audit](https://github.com/eliottcassidy2000/math/blob/18d3fd95e201bced2de6451b2603dbf8e8efc0b6/research/project11-slack-decoding-by-distinct-lattice-rays.md) finds the first unknown-base alternative, and the [fixed-base audit](https://github.com/eliottcassidy2000/translations/blob/472a600e369b75ba5459fee45a6d89ba48950f8d/sources/project11-slack-fixed-base-exact-ambiguity.md) follows powers of 3. There is also an exact *all-base* classification for a given exponent k. For the same report, a prime-power alternative with denominator q^k exists for some prime q **iff**
```
gcd(k,85680) divides at least one of 9,15,35,42,51,85.
```
In particular perfect fourth powers are ruled out at **every** height, even before requiring the base to be prime. Equivalently, the minimal forbidden divisibility patterns are 4,10,18,34,45,63,105,119,153,255.

## Why the problem is a power-map count

Use m=17, M=4352425, r=3066473 and L=mM. Set A=1−mr. The packet moduli are 25,49,11,17,19, and at most one may be bad. For each omitted packet b (b=1 means omit none), and each short remainder d=0,…,16, count unit bases q mod L satisfying
```
A q^k = d mod L/b.
```
At a prime ℓ with ambient exponent e=v_ℓ(L), let h=v_ℓ(L/b) and v=min(h,v_ℓ(A)). If ℓ^v does not divide d there are no roots. Otherwise reduce to q^k=u modulo ℓ^(h−v), with u obtained by dividing out ℓ^v and inverting A/ℓ^v. A zero remaining exponent puts no restriction on unit bases, contributing φ(ℓ^e). For positive remaining exponent f, reject a nonunit u. In the cyclic unit group of order T=φ(ℓ^f), u has gcd(k,T) preimages iff u^(T/gcd(k,T))=1; lift each preimage in φ(ℓ^e)/T ways to the ambient modulus. Multiply over local prime factors.

For each b the remainder is unique when present, since m divides L/b. If two different choices of omitted packet hold, the same d works for both and the congruence holds modulo all of L. Thus if N_b counts the unit bases when b is omitted, the total is Σ_(b≠1) N_b−4N₁. Because each local image depends only on gcd(k,85680), one evaluates just the divisors of the exponent of the ambient unit group, not an unbounded exponent or prime search. The feasible gcd classes form a downward-closed set under divisibility. Its maximal elements are exactly the six given above.

Each accepted unit class contains infinitely many prime bases by Dirichlet's theorem on primes in a reduced residue class. For each fixed k, all sufficiently large such bases actually give different rational coordinates from 14/243: equality would require 243d=5q^k with d≤16. The finite-height result therefore cannot be extended uniformly merely by allowing less common exponents. Asymptotically the fraction of prime bases that work for a given k is the class count divided by φ(L)=41126400, by the prime number theorem for fixed arithmetic progressions. For k=1 there are 1505 classes; for k=2 there are 3360, all with mod 49 omitted; for k=42 the count is 10080, the largest. Exactly 54816 of the 85680 exponent residues are feasible.

## Reproducible divisor census
```js
const P=[25,49,11,17,19], F=[[5,2],[7,2],[11,1],[17,2],[19,1]];
const L=73991225,A=1-17*3066473,lambda=85680;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a), mod=(a,m)=>(a%m+m)%m;
const phi=(p,e)=>e?(p-1)*p**(e-1):1;
function pow(a,n,m){let x=1;while(n){if(n%2)x=x*a%m;a=a*a%m;n=Math.floor(n/2);}return x;}
function roots(k,b,d){
 let N=1;
 for(const [p,e] of F){
  let q=L/b,h=0;while(q%p===0){q/=p;h++;}
  const H=p**h,v=gcd(A,H),R=H/v;
  if(d%v)return 0;
  if(R===1){N*=phi(p,e);continue;}
  const T=R-R/p,g=gcd(k,T),u=mod((d/v)*pow(mod(A/v,R),T-1,R),R);
  if(gcd(u,R)!==1||pow(u,T/g,R)!==1)return 0;
  N*=g*phi(p,e)/T;
 }
 return N;
}
const out=[];
for(let k=1;k<=lambda;k++)if(lambda%k===0){
 const a=[1,...P].map(b=>Array.from({length:17},(_,d)=>roots(k,b,d)).reduce((p,q)=>p+q,0));
 out.push([k,a.slice(1).reduce((p,q)=>p+q,0)-4*a[0]]);
}
const yes=out.filter(x=>x[1]),no=out.filter(x=>!x[1]);
const maximal=yes.filter(a=>!yes.some(b=>b[0]>a[0]&&b[0]%a[0]===0)).map(x=>x[0]);
const minimal=no.filter(a=>!no.some(b=>b[0]<a[0]&&a[0]%b[0]===0)).map(x=>x[0]);
if(String(maximal)!=="9,15,35,42,51,85"||String(minimal)!=="4,10,18,34,45,63,105,119,153,255")throw Error("antichain");
```

This is the packet model with the denominator shape restored, not a source assertion that arbitrary primes from these classes are admissible in the Lean selector.
