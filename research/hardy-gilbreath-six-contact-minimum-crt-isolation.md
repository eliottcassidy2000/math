# Exact CRT isolation costs for the three six-contact templates

The [cap-four six-contact census](https://github.com/eliottcassidy2000/math/blob/382bfcb90f879ce6d127da9f247c1a3c8c0c6406/research/riemann-gilbreath-six-contacts-cap-four-to-10-trillion.md) rules out all three actual cases up to starting point 10^13. In the conditional Dickson construction one wants each unmarked interior position automatically composite without forbidding any marked prime. The usual proof installs a separate large prime for every unmarked even offset. The exact minimum number of **odd auxiliary primes in a single CRT certificate** is instead 5, 6, 6:

| Half-gap word | Unmarked even offsets | Minimum primes | An isolating class for the start |
|---|---:|---:|---|
| 2343212343213 | 20 | 5 | 106714 mod 106743 |
| 2123432343213 | 20 | 6 | 5426938 mod 42992985 |
| 1234321234324 | 21 | 6 | 1027646 mod 5986365 |

Start odd throughout, equivalently retain the odd terms in each (odd-modulus) progression. All odd offsets from the start are then even. For sufficiently large positive starts, the installed odd-prime congruences cover every other interior nonmark and kill none of the marks. The third column minimizes the number of odd moduli, not their product. This does not establish even one new prime tuple or a consecutive six-contact witness.

## Exact optimization

An allowed class for a prime p covers all unmarked even offsets in one residue r modulo p provided none of the marks has that residue. We may skip p or choose one such class. If a class covers zero or one unmarked offset, it can be replaced at no increase in count by a fresh prime greater than the span, dedicated to a singleton. Conversely a prime greater than the span covers at most one offset. It therefore suffices to enumerate the small-prime classes covering at least two unmarks. For each union C of covered offsets, store the least number k of primes used to produce C and minimize k + (#unmarks − |C|). The exact mask counts at the last stage are respectively 4348, 2278, and 9901.

For declared start residue a mod M, the installed primes and the forbidden offset residues are
```text
(3,2) (7,1) (13,3) (17,12) (23,6)
(3,2) (5,2) (7,1) (71,18) (73,28) (79,46)
(3,1) (5,4) (7,3) (11,7) (71,8) (73,48)
```
Each pair means a ≡ −r mod p. All other primes retain admissibility on the CRT progression: at uninstalled primes the progression multiplier is invertible; at installed primes no mark is killed. Thus Dickson would still suffice, with much smaller finite isolation certificates.

## Replay

```js
const W=["2343212343213","2123432343213","1234321234324"];
const pop=n=>{let z=0;while(n){n&=n-1;z++;}return z;};
for(const w of W){
 const A=[0];for(const d of w)A.push(A.at(-1)+2*Number(d));
 const S=A.at(-1), U=Array.from({length:S/2-1},(_,i)=>2*i+2).filter(x=>!A.includes(x));
 let D=new Map([[0,0]]);
 for(let p=3;p<=S;p+=2){
  let prime=true;for(let d=2;d*d<=p;d++)if(p%d===0){prime=false;break;}
  if(!prime)continue;
  const Q=[];for(let r=0;r<p;r++){
   if(A.some(x=>x%p===r))continue;
   const mask=U.reduce((m,x,i)=>x%p===r?m|(1<<i):m,0);
   if(pop(mask)>=2)Q.push(mask);
  }
  const E=new Map(D);
  for(const [mask,k] of D)for(const q of Q){
   const s=mask|q;if(!E.has(s)||E.get(s)>k+1)E.set(s,k+1);
  }
  D=E;
 }
 const optimum=[...D].reduce((v,[s,k])=>Math.min(v,k+U.length-pop(s)),U.length);
 console.log(w,U.length,D.size,optimum);
}
```

## Independent product minimization

The parallel [minimum-modulus computation](https://github.com/eliottcassidy2000/math/blob/25618cfde286436bdf259d223d4777e042cd7105/research/gilbreath-six-contact-minimum-consecutive-prime-crt-guards.md) optimizes the product of the installed primes, including the parity guard. It finds moduli 213486, 881790 and 570570, with the same minimum numbers of odd primes. In the first template the certificate is the same as above once odd parity is imposed. In the last two templates their certificates have smaller product than the examples in this note.
