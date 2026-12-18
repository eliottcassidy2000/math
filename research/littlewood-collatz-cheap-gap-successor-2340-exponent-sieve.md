# An all-exponent 2340 clock for the cheap Collatz square-gap successor

The [two prime-square exclusions](https://github.com/eliottcassidy2000/abstract-structures/blob/defe06d647479262bf70ac53e514696dcf916af1/abstract-concepts/collatz-cheap-square-gap-successor-excludes-through-108.md) and [110 integer height fence](https://github.com/eliottcassidy2000/math/blob/0630066de23b283cec7f311099381225ee46fc28/research/collatz-cheap-square-mark-110-integral-height-fence-488386395-bits.md) concern the named word (2,1,2,3,c). The same local certificates can be compiled into a clock valid for *unbounded* c, not just the first candidates.

The two roots t,u satisfy
```
448 C u² - 81(C+3)t² = 4(47C+253),   C=2^c.
```
In a cycle both roots are divisible by 3 and c is even. Dividing by 9, integrality first requires c=2 mod 6. Reducing the divided equation mod 9 then leaves exactly c=2 mod 18: for c=2,8,14 mod 18 the possible u/3 residues are respectively {4,5}, empty, empty. The period is valid because 2 has order 18 modulo 81.

**Prime-square template.** Let p not divide 2·3·7·47·253, and suppose p divides 47C+253. The product of the coefficients of the two squares is then
```
448·81·C(C+3) = (224·9/47)^2 · 253 mod p.
```
If 253 is a nonsquare mod p, both roots must vanish mod p. Therefore v_p(47C+253)=1 is impossible. On the exponent rail, the rejected residues are exactly the solutions mod ord_p(2) after removing all exceptional lifts with 47·2^c+253=0 mod p². This describes this individual test, not all ways to fail.

**5 and 13 give a common cheap clock.** At p=5 the test hits c=0 mod 4 and its p² exception is c=0 mod 20. At p=13 it hits c=8 mod 12 and its p² exception is c=92 mod 156. Both primes see 253 as a nonsquare. Every c=2 mod 18 that is 0 mod 4 is 20 mod 36, so both tests apply to this entire shore. The two exceptional lifts and the base congruence combine to c=560 mod 2340. Consequently every actual cycle-eligible exponent must lie in
```
c = 2 mod 36   OR   c = 560 mod 2340.
```
The density of this surviving menu within the mod-18 rail is exactly 33/65; the second shore contributes just 1/130 of the original rail. This is a necessary exponent restriction, not a claim that any surviving exponent works. In particular 110 and 146 both survive these two primes.

## Finite replay and 144/1440 archive analogy

Checking all primes through 20000 with just this valuation-one rule excludes 3563 of the 5550 exponents c=110,128,...,99992. The first eight vetoes from this screen are 128 (5), 164 (5), 200 (13), 218 (2333), 236 (5), 272 (5), 308 (5), 326 (461). This is a finite replay of the infinite progression rule, not a certified cutoff in c.
```js
function power(b,e,m){let z=1n;while(e){if(e&1n)z=z*b%m;b=b*b%m;e>>=1n}return z}
let out=0,all=0,first=[];
const primes=[];
for(let p=5;p<=20000;p+=2){
  let ok=true;for(let q=3;q*q<=p;q+=2)if(p%q===0){ok=false;break}
  if(!ok || [7,11,23,47].includes(p))continue;
  const P=BigInt(p);
  if(power(253n,BigInt((p-1)/2),P)===P-1n)primes.push(P);
}
for(let c=110;c<=100000;c+=18){
  all++;
  for(const p of primes){
    if((47n*power(2n,BigInt(c),p)+253n)%p) continue;
    if((47n*power(2n,BigInt(c),p*p)+253n)%(p*p)){
      out++;if(first.length<8)first.push([c,Number(p)]);break;
    }
  }
}
if(all!==5550 || out!==3563)throw Error([all,out]);
```
The old [144-to-1440 carry comparison](https://github.com/eliottcassidy2000/math/blob/36e85fccfaf016bbac4d36a96d978c9b8a29b739/research/collatz-144-decimal-lifts-five-adic-shell.md) also distinguishes an ambient extra digit from a named phase test. Here the mechanism is exact but different: the 5 and 13 tests must be attached to the *same* exponent, and neither can exclude its own prime-square lift. Keeping the named residue cures the ambiguity without implying that a longer prime list resolves the integer Pell obstruction at 110.
