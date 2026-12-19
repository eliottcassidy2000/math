# Six-contact prime-edge templates: finite exclusion and interloper price

The [raw gap-eight classification](https://github.com/eliottcassidy2000/math/blob/32265c1f07698d9aec26bc3e3d7dc81caa1b33e8/research/gilbreath-cap-four-prime-right-edge-five-contacts.md) leaves three admissible fourteen-prime templates for six zero contacts. None is realized by consecutive primes with first prime at most **20,000,000,000,000**. This is a finite exclusion, not a new unconditional upper bound of five.

## Exact search

Convert each half-gap word to offsets H by doubling partial sums and adjoining zero. Above 400, generate admissible residues modulo the product of primes through 31, namely 200560490130, by CRT. Then reject starts hitting a marked composite class at any prime through 397. For every surviving start, at least one marked entry fails a strong probable-prime test. A failure is a rigorous compositeness certificate; no correctness assumption about passing bases is needed for the exclusion, because there are no full packages of passing entries. All starts at most 400 were tested independently by trial division.

| Half-gap word | wheel survivors above 400 | through 397 | all 14 marked prime candidates |
|---|---:|---:|---:|
| 2343212343213 | 27,139,919 | 13,813 | 0 |
| 2123432343213 | 32,567,924 | 16,595 | 0 |
| 1234321234324 | 32,567,924 | 16,499 | 0 |

Below 401 the complete marked-prime lists occur only at 13, 13, and 11 respectively, and have interlopers 19, 31, and 19. Start 13 in the second template, for example, omits the prime at offset 18.

## The two leading candidates tie on prime tuples but not on consecutive tuples

The last two templates have the same occupied-residue count at every prime: check through 67, and beyond that every marked offset is distinct. Thus their 14-prime singular series are identical. For passage from prime tuple to **consecutive** prime tuple, the second template has possible extra prime offsets {18,28,46}, and the third {8,48}. These are the only singly admissible interlopers: test each augmented tuple modulo primes through 67 (larger moduli are automatic). For all 15-element augmentations a common positive factor, from the local normalizations and the tail beyond 67, may be suppressed. In the order just listed their exact remaining numerators over common denominator 35224440615606707 are
```
1124597760, 1968046080, 1265172480
2024275968, 1265172480
```
obtained by multiplying (p−occupied)/p over primes through 67. The first sum exceeds the second by 1068367872 in those units. Under prime-tuple asymptotics with error o(X/log^15 X) for these finitely many 14-, 15- and 16-form patterns, subtract individual interlopers and use a two-interloper upper bound for the remainder. The third template then beats the second at order Li_15(X), despite their exactly equal leading term. This is conditional comparison, independent of the finite exclusion.

## Compact replay

```javascript
const W=["2343212343213","2123432343213","1234321234324"];
const N=20000000000000, P=[];
function small(x){if(x<2)return false;for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true;}
for(let p=2;p<400;p++)if(small(p))P.push(p);
function passes(x){
  const n=BigInt(x);let d=n-1n,h=0;while(d%2n===0n){d/=2n;h++;}
  next:for(const a of [2n,3n,5n,7n,11n,13n,17n]){
    let y=1n,z=a;for(let e=d;e;e>>=1n){if(e&1n)y=y*z%n;z=z*z%n;}
    if(y===1n||y===n-1n)continue;
    for(let j=1;j<h;j++){y=y*y%n;if(y===n-1n)continue next;}
    return false;
  }return true;
}
for(const w of W){
  const H=[0];for(const i of w)H.push(H.at(-1)+2*Number(i));
  const T=P.map(p=>{const b=new Uint8Array(p);for(const h of H)b[(p-h%p)%p]=1;return [p,b];});
  let M=1,R=[0];for(const [p,b] of T)if(p<=31){
    const V=[];for(const r of R)for(let j=0;j<p;j++){const x=r+j*M;if(!b[x%p])V.push(x);}
    R=V;M*=p;
  }
  const U=T.filter(([p])=>p>31);let a=0,b=0,c=0;
  for(let u=0;u<=N;u+=M) candidate:for(const r of R){
    const x=u+r;if(x<=400||x>N)continue;a++;
    for(const [p,ban] of U)if(ban[x%p])continue candidate;b++;
    if(H.every(h=>passes(x+h)))c++;
  }
  console.log(w,a,b,c,Array.from({length:401},(_,x)=>x).filter(x=>H.every(h=>small(x+h))));
}
```

All candidate starts and modular remainders outside the strong tests are exact safe JavaScript integers. This does not constrain the anchored prime-2 apex.
