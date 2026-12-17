# The 7/31 Collatz Pell pair unfolds the entire 31-adic clock

In the [fixed-pair third-square-join compiler](https://github.com/eliottcassidy2000/math/blob/1e591d766e099b20d6b6b403d1a0ffce51a67e9d/research/collatz-third-square-join-exclusion-76-suffix-height-quotient.md), the marked orbit is
```
X_e+Y_e sqrt(6) = (1+sqrt(6))(5+2 sqrt(6))^e.
```
The norm is −5. The joint reads **Y² mod 7 and Y² mod 31^b** recover the exact exponent phase **mod 16·31^(b−1)** for every b≥1. The 31-power read by itself always folds that phase in pairs. The same single mod-7 read removes the fold at *every* precision; increasing the mod-7 precision is unnecessary. This is a compiler/readout statement, not a 79-step exclusion or a solution to Collatz.

## The base reflection, not a new seam

The 7-word is (1,0,1,2), with period four. The 31-word has exact period 16 and is
```
1 18 18 1 9 4 2 28 5 19 19 5 28 2 4 9.
```
The reflection on the latter is e↦3−e mod 16. For equal 31-reports, either the two phases coincide or they are reflected. In the reflected case their residues mod 4 are swapped by i↦3−i; the 7-word distinguishes both swaps, 0↔3 and 1↔2. The mod-31 word also shows Y never zero, and X never zero because X²=6Y²−5. Thus higher lifting cannot split both signs simultaneously at any phase.

Write U=5+2√6. At 31² the exact calculation is U^16≡−1+12·31√6. Mod 31 the order is 32 and its half-turn is −1; the first lifted coefficient is a unit. Therefore the mod-sign period mod 31^b is d_b=16·31^(b−1), by the binomial lifting of −U^16. In the unramified quadratic ring at 31 the norm-one group mod 31^b has 32·31^(b−1) elements (32 residue elements and 31 lifts at each step). Thus U generates it, and conjugation continues to give a partner phase on this same orbit. It cannot fix a phase, since already the reflection mod 16 has odd center 3.

Suppose squared reports agree mod 31^b. Since both coordinates are units, factorization of two squares shows Y agrees up to sign and the norm then shows X agrees up to sign. Consequently the two elements agree up to overall sign or signed conjugation. The first case is the identical phase mod d_b; the second is ruled out by the mod-7 read as above. This uses the **same linked exponent** at both primes, in the sense of the [shared-clock join tree](https://github.com/eliottcassidy2000/math/blob/7241d43aad40a0f5bd478b2cb872adf07ddfec71/research/collatz-pell-shared-clock-join-tree-and-triangle.md).

## Direct digit read, no full clock enumeration

Start with the length-16 lookup. If e mod d_b is already known, at precision b+1 write e'=e+d_b j with j mod 31. Squaring the second coordinate after multiplying by U^(d_b j) gives
```
Y_(e')² ≡ Y_e² − 24 X_e Y_e · 31^b j  (mod 31^(b+1)).
```
Indeed (−U^16)^(31^(b−1))≡1−12·31^b√6 at the named precision. The slope −24X_eY_e is always a unit mod 31. Divide the new residue difference by 31^b, then solve one linear congruence. This is exact digit transport, not a search through 31 candidate phase lifts. The analogous [large-prime two-reflection relay](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan-collatz-pell-two-reflections-and-37643-relay.md) makes the distinction between removing an observation fold and proving the underlying integer candidate real. In the actual Collatz compiler a square-obstruction flag is coarser than the raw Y² read. This result therefore does not imply that the two existing Boolean flags alone recover a Pell exponent. It gives a concrete test for the final landing-4 cases: whether a joint veto can be exposed by projecting to this unfolded phase before introducing an unrelated prime digit.

## Replay

```js
const mod=(x,p)=> (x%p+p)%p;
const mul=([x,y],[u,v],p)=>[mod(x*u+6n*y*v,p),mod(x*v+y*u,p)];
function pow(t,e,p){let x=[1n,0n];for(;e;e>>=1n,t=mul(t,t,p))if(e&1n)x=mul(x,t,p);return x;}
function state(e,p){return mul([1n,1n],pow([5n,2n],e,p),p);}
function square(e,p){const y=state(e,p)[1];return y*y%p;}
const A=Array.from({length:4},(_,i)=>Number(square(BigInt(i),7n)));
const B=Array.from({length:16},(_,i)=>Number(square(BigInt(i),31n)));
if(String(A)!=="1,0,1,2"||String(B)!=="1,18,18,1,9,4,2,28,5,19,19,5,28,2,4,9")throw Error("base words");
if(String(pow([5n,2n],16n,961n))!=="960,372")throw Error("lift");
for(let b=1n;b<=3n;b++){
 const P=31n**b,d=16n*31n**(b-1n),both=new Set,sole=new Set;
 for(let e=0n;e<d;e++){
  const z=square(e,P);both.add([square(e,7n),z].join());sole.add(z);
  if(b<3n){const Q=P*31n,[x,y]=state(e,Q);for(const j of [1n,6n,30n]){
   if(square(e+d*j,Q)!==mod(y*y-24n*x*y*P*j,Q))throw Error("digit");}}
 }
 if(BigInt(both.size)!==d||BigInt(sole.size)!==d/2n)throw Error("fiber size");
}
```

## When the raw mod-7 read may be replaced by one square flag

A mod-7 flag that reports whether aY²+b is a square (including zero), with a≠0, splits both reflected pairs iff b/a is 2 or 3. A reflection exchanges square values 1 with 2 and 0 with 1, so the required pattern on Y²=0,1,2 is 101 or 010. Divide by a. If a is a square, membership is in {0,1,2,4}, so testing the seven starts of a length-three run gives offsets 2 and 3. If a is nonsquare, membership is instead in {0,3,5,6}; testing cyclic starts gives the same two offsets, with the patterns exchanged. This suffices across every 31-adic lift, since only the phase mod 4 is used. It does not assert that an arbitrary 7/31 Boolean-flag pair has the information of a full 31-power residue.
