# The full square read gives a uniform square-root Fermat offset sieve

Use the [Fermat height-fence chart](https://github.com/eliottcassidy2000/math/blob/f63143534f1d700c3cc5229a6ea4469cce2d4aea/research/fermat-rational-ray-height-fence.md): n≥2, M=2^(2^(n−1)), F=M²+1 and h=M−a. An integral orientation a²+b²=F has b²=2Mh−h²+1. The neighbor sieve checks only special prime divisors of h−1, h or h+1. Keeping the **entire square test at each small prime**, including primes not dividing any of the three neighbors, gives
```
# {h∈I∩Z : 2Mh−h²+1 is an integer square} ≪ √H
```
for every interval I of length H≥2, with one absolute constant, **uniform in the Fermat rung and the interval's location**. This upper bound does not assert that a second orientation exists.

## Exact local count and uniform bad-prime loss

For an odd prime p not dividing F, translate x=h−M. The equation becomes x²+b²=F modulo p. If χ is the Legendre symbol and Z_p=#{x∈F_p:x²=F}, then the number of allowed h classes is
```
ν_p = (p + Z_p − χ(−1))/2 ≤ (p+3)/2.
```
Indeed ∑_x χ(x²−F)=−1: the equation y²=x²−F becomes (x−y)(x+y)=F and has p−1 solutions. Thus ∑_x χ(F−x²)=−χ(−1). Counting squares including zero proves the formula. This is an exact sign-table read across all x, not just a single Jacobi symbol of a neighbor.

The excluded primes have bounded total sieve weight. For any p|F, ord_p(2)=2^(n+1), so p≡1 mod 8. Quadratic reciprocity gives (2/p)=1, whence that order also divides (p−1)/2. In particular p≥2^(n+2)+1. Therefore
```
Σ_(p|F) (log p)/p ≤ (log F)/(2^(n+2)+1) < 1
```
uniformly. This is the useful contribution of the [Fermat doubling/Bott clock](https://github.com/eliottcassidy2000/math/blob/8ee13e71f68aed5d2cf78c50dd4e42897061bfed/05-knowledge/results/fermat_bott_doubling_gaussian_petersen_spin_20261209.md): it bounds the weight lost by skipping primes dividing the discriminant. It does not tell which offsets survive the full square read.

## Larger sieve inside an arbitrary interval

For N distinct surviving h and any p with ν_p allowed classes, Cauchy–Schwarz bounds the number of ordered distinct pairs agreeing mod p below by N²/ν_p−N. For each pair the sum of log p over agreeing primes is at most log H, since their product divides its nonzero difference. Summing over good odd primes up to Q and rearranging gives
```
N ( Σ log(p)/ν_p − log H ) ≤ Σ log p − log H.
```
By the prime Mertens estimate, 1/ν_p≥2/(p+3), and the uniform bad-prime weight above, the first sum is at least 2 log Q−C for an absolute C. The second sum is O(Q). Choose Q=K√H with an absolute K large enough to make the left parenthesis at least one. This proves the bound. It also applies on any fixed progression h=A t+B, A≠0, to intervals in t: skip primes dividing A as well (only a fixed extra cost). In particular it applies to each of the two exact mod-24 inverse table lanes separately.

## What the old Collatz table reads

For n≥3 in the noncanonical positive chart a>b, one has 0<h<M/2. The odd parts of h−1 and h+1 are genuinely different norm gates: the former requires all its prime factors in 1,7 mod 8 and the latter in 1,3 mod 8. At an odd ℓ dividing h, v_ℓ(b²−1)=v_ℓ(h), since 2M−h is a unit there. The sign of b mod ℓ chooses exactly one of b±1; the total Jacobi symbol does not store these choices. This separates the two characters and the local lift bits in the [old mod-eight table dictionary](https://github.com/eliottcassidy2000/math/blob/b4de8536d7d671c847c591b6193149cbdbf74b7c/05-knowledge/results/chanpak_mod8_synthesis_span3_20261115/SYNTHESIS.md).

The dyadic and ternary gates give further marked addresses. For even h, v₂(b²−1)=2v₂(h), so 4|h and the two neighbor valuations of b are 1 and 2v₂(h)−1. For odd h>1, the size bound gives v₂(h²−1)<v₂(2Mh), so v₂(b²)=v₂(h²−1) is even. As the two h-neighbor valuations are 1 and at least 2, the larger is odd and at least 3, giving h≡±1 mod 8. Also F≡2 mod 3, so 3∤a,b and h≠1 mod 3. Thus the allowed odd offset classes modulo 24 are 9,15,17,23. The literal inverse-table charts (h−1)/6 on h≡1 mod 8 and (h+1)/6 on h≡7 mod 8 require h≡1 and −1 mod 24 respectively. Only the latter is among these offset classes. The other three odd classes must not silently be passed through either aligned inverse chart. This statement is about inserting the **offset itself** as the table argument; other arithmetic coordinates move the addresses. It is not a Collatz descent theorem.

The local count was checked on 215 nondegenerate prime/rung cases. A direct F₅ orientation check uses the Fermat index n=5 (not the field with five elements); its sole noncanonical positive ordered orientation is a=62264,b=20449, h=3272.

```js
function pow(a,n,p){let z=1;while(n){if(n%2)z=z*a%p;a=a*a%p;n=Math.floor(n/2);}return z;}
const primes=[];for(let p=3;p<=97;p+=2)if(primes.every(q=>p%q))primes.push(p);
let checks=0;for(let n=2;n<=10;n++)for(const p of primes){
 const M=pow(2,2**(n-1),p),F=(M*M+1)%p;
 if(!F)continue;
 const R=new Set(Array.from({length:p},(_,s)=>s*s%p));
 const hits=Array.from({length:p},(_,h)=>h).filter(h=>R.has((2*M*h-h*h+1+p*p)%p)).length;
 const z=Array.from({length:p},(_,x)=>x).filter(x=>x*x%p===F).length;
 const e=p%4===1?1:-1;
 if(2*hits!==p+z-e)throw Error([n,p,hits]);checks++;
}
const m=65536,N=m*m+1;let f=[];
for(let a=Math.ceil(Math.sqrt(N/2));a<m;a++){const b=Math.sqrt(N-a*a);if(Number.isInteger(b))f.push([a,b,m-a]);}
if(checks!==215||JSON.stringify(f)!=="[[62264,20449,3272]]")throw Error(JSON.stringify({checks,f}));
```
