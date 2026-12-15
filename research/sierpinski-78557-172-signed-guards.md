# A 37-free cover of 78,557 needs at least 172 primes

For this fixed multiplier, the [earlier 26-guard certificate](https://github.com/eliottcassidy2000/math/blob/853d3bf474c14f50d3c2284f90a592815ca7932a/research/sierpinski-78557-forced-37-disjoint-signed-guards.md) extends to 172 pairwise-coprime signed guards. For a finite cover let P be the lcm of its prime orders of 2. Each signed e represents arbitrarily large positive n=e mod P, so a covering prime must divide 78557·2^e+1 for e≥0, or 78557+2^(-e) for e<0. These are odd. Removing all powers of 37 leaves a guard that must still contain a covering prime if the bank omits 37. Pairwise coprimality forces distinct primes. This bounds a cover, not the minimum Sierpiński multiplier.

All 146 added guards lie over e=27 mod 36, the lone uncovered address of the Selfridge clock after removing 37. No factorization, probable-prime test, or environmental dependency is needed.

```js
const k=78557n, S=[-369,-345,-333,-321,-297,-261,-225,-197,-189,-153,-117,-81,-45,-9,27,63,116,135,171,185,207,243,279,299,315,351];
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function guard(e){
  let x=e>=0?k*(1n<<BigInt(e))+1n:k+(1n<<BigInt(-e));
  while(x%37n===0n)x/=37n;
  return x;
}
const V=[];
function keep(e){const b=guard(e);if(b<=1n||!V.every(a=>gcd(a,b)===1n))return false;V.push(b);return true;}
for(const e of S)if(!keep(e))throw Error('seed');
let added=0;
for(let r=0;r<=4500;r++)for(const e of r?[r,-r]:[0]){
  if(keep(e)){if((e%36+36)%36!==27)throw Error('rail');added++;}
}
if(V.length!==172||added!==146)throw Error('count');
console.log(V.length);
```

The finite period alone does not preserve the distinct-prime lower bound. The retained signed lifts are the certificate.
