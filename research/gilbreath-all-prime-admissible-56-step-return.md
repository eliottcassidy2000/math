# The 56-step Gilbreath return survives every prime test

The [new primitive return found modulo 1155](https://github.com/eliottcassidy2000/math/blob/0cce154d0f5c71e6cda11c525119c160863a5638/research/gilbreath-wheel-1155-entropy-and-new-primitive-return.md) is actually an **integer return**, and it can be combined freely with all the old four-site primitive returns in a single admissible carrier. This raises the exponential rate of an all-prime-admissible family strictly above 2^(1/4), to at least 1.1892161845… per sign. Every word in the new family also has a positive constant row one level after the folded signs, in the sense detailed below. Consecutive-prime realization remains conditional; these are interior patterns, not the leading column.

## One admissible alphabet of positions for all return words

Use x₀=x₁=0 and x_(i+2)=2x_(i+1)−x_i+σ_i. The long word has signs

    +^7 −^3 +^7 −^22 +^7 −^3 +^7.

Its last pair is (0,0), never reached earlier after the start, and its positions lie in [0,154]. Adjoin its positions to the old shifted four-site corridor {0,1,3,4}. Their union S has 29 elements. The exact numbers of residues represented at the only relevant odd primes are

    p       3   5   7  11  13  17  19  23  29
    |S mod p|
            2   4   6   9  11  15  15  20  22.

Every p>29 has more residues than there are points in S. Thus **the same S** works for every concatenation, not a choice of modular translation that depends on which word is read. Concatenations at the marked return state have a unique cut at each first return. The [exact four-site language](https://github.com/eliottcassidy2000/math/blob/c1e90dbadd35d93a768c875db17ceaa3f130728f/research/gilbreath-four-site-wheel-exact-return-language.md) has one primitive of each length 4m, and at m=14 we have added a genuinely different primitive. With t marking four sign steps, the primitive generating function is t/(1−t)+t^14. The number of tapes is counted exactly in this named family by

    1 / (1−t/(1−t)−t^14) = (1−t)/(1−2t−t^14+t^15).

The smallest positive root of t/(1−t)+t^14=1 gives the asserted rate t^(-1/4).

## Preserve a positive next row, not just zeros

For a tape with L signs take an odd Q≥3 divisible by all odd primes ≤L+2. Set G₀=11Q and G_(i+1)−G_i=σ_i(1+Q·1_[i odd]). Every primitive is balanced separately on each parity. For the new word the partial sum of signs is in [−11,11] and the partial sum on odd steps is in [−7,4], with each sum zero at the end. The old primitives are covered by these ranges. Therefore every half-gap lies in [4Q−11,15Q+11], independently of how many primitives concatenate at this Q. The absolute first differences of the half-gaps alternate 1,1+Q, so **their** next row is exactly Q, not zero.

Build physical offsets D₀=0, D_(i+1)=D_i+2G_i. Their residues modulo Q are 2x_i, because the signed increment is σ_i modulo Q and the initial half-gap is zero modulo Q. The normalized x_i still reset at each seam. This is a modular reset for the lifted tape; no claim of an exact integer reset in the lifted position coordinate is needed. For odd primes dividing Q, multiplying by 2 preserves residue-set size, and the table above applies. At 2 all offsets are even; at a prime above L+2 there are too few offsets to saturate it. Hence the finite pattern is an admissible prime tuple. A finite hole-blocking CRT followed by Dickson would realize each tape on consecutive primes, as in the four-site proof. There is no unconditional prime occurrence or upper bound on the leading column here.

## Replay of the extra primitive and all local tests

```js
const w=[7,-3,7,-22,7,-3,7].flatMap(v=>Array(Math.abs(v)).fill(Math.sign(v)));
let a=0,b=0,m=0,n=0;
const S=new Set([0,1,3,4]);
for(let i=0;i<w.length;i++){
 [a,b]=[b,2*b-a+w[i]];S.add(b);
 if(a===0&&b===0&&i!==w.length-1)throw Error("early");
 m+=w[i];if(i%2)n+=w[i];
 if(m < -11||m>11||n < -7||n>4)throw Error("gap range");
}
if(w.length!==56||a||b||m||n||S.size!==29||Math.max(...S)!==154)throw Error("return");
const P=[3,5,7,11,13,17,19,23,29];
if(P.map(p=>new Set([...S].map(x=>x%p)).size).join()!=="2,4,6,9,11,15,15,20,22")throw Error("wheel");
```
