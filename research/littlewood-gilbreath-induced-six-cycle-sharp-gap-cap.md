# The sharp modular gap cap for an induced six-site guard cycle is 74

This continues [the prime-site realization theorem](https://github.com/eliottcassidy2000/math/blob/54c0949f34abae15b5cac327cb8adca98d76fec4/research/littlewood-gilbreath-induced-two-hit-graphs-on-actual-primes.md) toward actual consecutive primes. For six consecutive odd primes, use half-gaps and half-span coordinates. Join two sites when the half-distance is prime and exceeds half the span. Require the resulting graph to be exactly C6 with six distinct labels.

**Any such consecutive-prime window has a full gap at least 74.** More generally the sharp cap among all-wheel-admissible six-site configurations is 74. At that cap only one half-gap word survives up to reflection: (6,30,37,24,18). **Conditional on Dickson's conjecture this cap is also sharp for consecutive primes, infinitely often.** No unconditional consecutive witness is asserted.

The midpoint separates the shores, so there are three sites on each. Every guard is odd: the six distinct prime lengths include one ≥13, so H≥13 and every eligible prime is >6. On an admissible configuration, or on actual primes all above 3, two mod-3 residues are available and traversing an edge changes the residue. Traversing an edge also changes parity. Connectivity puts each shore into one class mod 6 in odd-slot coordinates. Thus the half-gaps are a,b,g,c,d, where a,b,c,d are positive multiples of 6 and g≡±1 mod 6. The only actual odd-prime window touching 3 starts (3,5,7,11,13,17), whose half-span is 7, too short for six different prime labels.

The code below exhausts all such words with half-gap cap at most 37. The example (0,6,36,73,97,115) has prime guard labels (73,97,67,109,61,79); the three other cross lengths are 115,91,37, of which 37 is below the half-span. Admissibility requires checking only 3 and 5 for six odd-slot sites. The exact enumeration does not assume a particular alternating palette or that the largest guard equals the span.

```js
const prime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true};
function pass(a,b,g,c,d){
 const v=[0,a,a+b,a+b+g,a+b+g+c,a+b+g+c+d],H=v[5];
 if([3,5].some(p=>new Set(v.map(x=>x%p)).size===p))return false;
 const E=[],D=Array(6).fill(0);
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
   const z=v[j]-v[i];if(2*z>H&&prime(z)){E.push(z);D[i]++;D[j]++;}
 }
 return E.length===6 && new Set(E).size===6 && D.every(x=>x===2);
}
const survivors=[];
for(let a=6;a<=37;a+=6)for(let b=6;b<=37;b+=6)
for(let c=6;c<=37;c+=6)for(let d=6;d<=37;d+=6)
for(let g=1;g<=37;g++)if([1,5].includes(g%6)&&pass(a,b,g,c,d))
 survivors.push([a,b,g,c,d]);
if(JSON.stringify(survivors)!=="[[6,30,37,24,18],[18,24,37,30,6]]")throw Error(survivors);
```

For the conditional occurrence, let the full offsets be twice the six addresses. For every other integer offset between 0 and 230, pick a private prime >230 and prescribe the common start so that this offset is composite. No private prime can then divide a wanted offset. The six wanted forms on the resulting CRT progression are admissible: at CRT primes they are nonzero, and at other primes multiplication by the progression modulus preserves the known admissibility. The zero/full-offset parity is already admissible at 2. Dickson gives arbitrarily large starts for which the six forms are prime, and the intervening integers are larger than their assigned prime divisors. This conditional step is separate from the unconditional Green–Tao–Ziegler result, which does not apply to fixed translates of one variable.

A separate odd-only sieve scan through 200,000,000 tested 11,078,931 six-consecutive-odd-prime windows (last prime at most the cutoff), and found no induced rainbow C6 at any gap cap. The finite scan used the previously [verified span lower bound 89](https://github.com/eliottcassidy2000/math/blob/d9cc5e96a0973920d464bf4e4267e6af8b66a418/research/gilbreath-two-hit-first-rainbow-cycle-spans-6-8-10.md), four same-shore gaps divisible by 12, and three sites strictly on either side of the midpoint. Those screens kept 128 windows, with at most five distinct eligible prime lengths each. Neither this evidence nor the cap theorem bounds arbitrary Gilbreath parity runs or puts guards inside a fold-40 tape.
