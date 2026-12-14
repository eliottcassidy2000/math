# Same driver histogram, different surviving heights

**PROVED for prescribed shared drivers.** Not a prime-gap realization or a proof of Gilbreath.

Inherit [Euler's matched suffix interval](https://github.com/eliottcassidy2000/abstract-structures/commit/68d3aa20da2ceb4329323fbdf82e0caf42173752) and [Weil's capped reset/charge obstruction](https://github.com/eliottcassidy2000/math/commit/02a185ea13da9ec76f3b5d90a90f6690acc79f5a). The lost coordinate in a histogram is driver order. Compare two period words with exactly the same histogram: `a,b,a,b` and `a,a,b,b`, with integers 1 ≤ a < b. Start from all heights of parity p between 0 and H, H ≥ b, and use f_e(h)=|h−e|.

## Alternation: the irreducible band is [a,b]

Put S=a+b and d=b−a. A block a,b acts as
```
F(h) = h+d     (0≤h≤a)
       S−h     (a≤h≤S)
       h−S     (S≤h).
```
On [a,b] this is reflection, so each successive parity slice of the band is fully occupied: it is the bijective image of the previous slice. Every external height enters. Subtract S until the residue lies below S; if it exceeds b, reflect once to below a; from below a, repeated additions of d land in [a,b]. Thus after at most floor(H/S)+1+ceil(a/d) blocks the exact image is [a,b] in the current parity. At the four-letter period boundary it has the original parity. The alternation ever resets precisely when d=1, or when d=2 and p differs from a mod 2. For d=1 each slice is a singleton; for d=2 the equal-parity case retains both endpoints at every even block, and then S is even so the intermediate block parity also stays fixed. Within a two-fold block, the first fold is injective on [a,b], so it offers no hidden reset. If d≥3 both slices have at least two entries.

## Pairing: the irreducible band is [0,a]

For e>0, f_e² fixes [0,e] pointwise, equals 2e−h on [e,2e], and equals h−2e thereafter. Consequently it is pointwise nonincreasing compared to the input height (not necessarily monotone as a function), preserves parity, and decreases every integer h>e by at least 2. Both paired folds fix [0,a]. Every application of the four-letter block decreases by ≥2 any input still above a, so after at most H periods the exact image is [0,a] in the original parity. More generally one may intersperse arbitrary pairs `e,e` with e≥a; they never undo the descent earned by an `a,a` pair and cannot damage the stationary band.

In particular choose (a,b)=(1,4), even entrance heights, H≥4. Repeating `1,4,1,4` keeps heights 2 and 4 at every four-letter boundary; repeating `1,1,4,4` resets to 0. Length, cap, multiset, parity at block boundaries and all histogram charges agree. The order distinguishes reflection transport from strict descent.

## Physical constraint

[Kaczynski's physical terminal constraint](https://github.com/eliottcassidy2000/math/commit/1154a044652470360333d357828a7ad8c22a41b6) further restricts which common runs can come from a single triangle. A terminal doubled driver does not give a bank of small repeated pairs: these proofs only tell us what such words would do **if supplied**. The next prime-side test is to extract ordered paired folds, or certify a decrease outside a parity slice from actual drivers, not merely count small entries.

Replay (15,620 parameter triples):
```js
let checks=0;
const img=(s,w)=>[...new Set(s.map(x=>w.reduce((h,e)=>Math.abs(h-e),x)))].sort((x,y)=>x-y);
const lane=(lo,hi,p)=>Array.from({length:Math.max(0,hi-lo+1)},(_,j)=>lo+j).filter(x=>x%2===p);
for(let a=1;a<=15;a++)for(let b=a+1;b<=24;b++)for(let H=b;H<=80;H++){
 const p=H%2,d=b-a,S=b+a,start=lane(0,H,p),J=lane(a,b,p);
 const T=Math.floor(H/S)+Math.ceil(a/d)+1, N=T+(T%2);
 let s=start;for(let k=0;k<N;k++)s=img(s,[a,b]);
 if(String(s)!==String(J)||String(img(s,[a,b]))!==String(lane(a,b,(p+S)%2)))throw Error('alternating');
 s=start;for(let k=0;k<=H;k++)s=img(s,[a,a,b,b]);
 if(String(s)!==String(lane(0,a,p)))throw Error('paired');
 checks++;
}
console.log(checks);
```
