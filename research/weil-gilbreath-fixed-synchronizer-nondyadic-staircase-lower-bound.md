# Non-dyadic lower bounds for the fixed 1,2,2,... word

Write n for the moving suffix width and H≥2 for its initial height cap. Let q be the largest power of two at most n, M=2q, and let d be the largest number of the form M−2^a not exceeding n (a between 0 and log2 q). Thus q≤d≤n. The fixed constant-one moving boundary requires at least q(H−1) appends in the worst case, by [Riemann's dyadic feeder](https://github.com/eliottcassidy2000/math/blob/f421ac53ecf5da6dd612300163993222176894b4/research/riemann-gilbreath-universal-positive-one-two-synchronizer.md). For even H the improved lower bound is
```
q(H−2)+d.
```
It is strictly stronger when d>q. It applies both to cooling and to merging a suitable parity-compatible pair.

For d≥2, place a binary feeder in the first d−1 slots. Choose its initial parity phase by reversing its motion from the all-zero state at time d−1. Its last slot is zero through time d−1. From that state, label time d+s by s≥0. The boundary is constantly 1 and the feeder update multiplies the parity generating series by (1+z)^−1 at each step; use constant coefficient 1 for the boundary and coefficients z^1,...,z^(d−1) for the feeder slots. Thus at time d+s the driving bit is the parity of binom(d−1+s,d−1). By the binary product expansion, it is one iff s shares no binary one with d−1. Since d−1=M−1−2^a has all lower log2 M bits set except bit a, there are pulses only at s=0 or 2^a modulo M. Equivalently pulse times are d,M,M+d,2M,... . If d=1 use the constant-one boundary directly.

In slot d put height H, versus H−2 in the comparison edge. Before the (H−1)-st pulse the two remain distinct; at that pulse they both reach 1. This follows by iterating x↦|x−1| at pulses, and doing nothing on zeros. Earlier feeder slots stay binary, and padding with further slots cannot change the tracked slot. For even H the decisive pulse is odd-numbered and arrives at q(H−2)+d. For odd H it is even-numbered and arrives at q(H−1). This is a synthetic integer-strip example.

## Exact finite evidence and remaining test

Exhausting all entrance vectors of widths 1 through 7 and caps 3 through 7 (3,812,964 vectors) gives:
```
H=3:  2  4  4  8  8  8  8
H=4:  3  6  7 12 12 14 15
H=5:  4  8  8 16 16 16 16
H=6:  5 10 11 20 20 22 23
H=7:  6 12 12 24 24 24 24
```
Each entry matches the appropriate lower bound. The conjecture for H≥3 is that these two formulas are always exact. At H=2 the [sharp answer](https://github.com/eliottcassidy2000/math/blob/67f0d0787173bea82fd51deb7f3f04474c35896b/research/weil-gilbreath-fixed-cap-two-exact-linear-cooling.md) is n, which can exceed d. The general upper bound [n(H−1)](https://github.com/eliottcassidy2000/math/blob/48ccec2cdab1b20330ab2e31fdcdfdc682596d7c/research/erdos-gilbreath-diagonal-maxima-linear-synchronizer.md) is not replaced by the conjecture. A proof would have to show that nonbinary upstream states cannot beat the best binary feeder.

```js
const answer=[];
for(let H=3;H<=7;H++){
 let row=[];
 for(let n=1;n<=7;n++){
  let best=0;
  for(let v=0;v<(H+1)**n;v++){
   let A=[],i=v;
   for(let j=0;j<n;j++){A.push(i%(H+1));i=(i-i%(H+1))/(H+1);}
   let t=0;
   while(A.some(x=>x>1)){
    let b=1;for(let j=0;j<n;j++)b=A[j]=Math.abs(A[j]-b);t++;
   }
   if(t>best)best=t;
  }
  row.push(best);
 }
 answer.push(row);
}
console.log(answer);
```

Atlas connections: [same-address transport](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) keeps the feeder attached to a moving slot, [joint witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) retain one phase for the whole sequence of pulse times, and the [local/global distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) separates a binary generating series from the integer high-state it drives. This does not set or bound future prime gaps.
