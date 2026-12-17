# Bounded gaps and the mod-three wheel still allow arbitrarily delayed wall failures

The [unbounded-delay family](https://github.com/eliottcassidy2000/math/blob/7f9aacfc03ce136180c31fc9979b03d57321978b/research/ramanujan-gilbreath-every-delayed-wall-break-single-four-shock.md) used repeated gaps two and a final gap growing with the delay. Neither is essential. The following two synthetic tapes keep **all gaps at most 18** and have no multiple of 3 after the initial prime 3. Both endpoints, every label modulo 12, and the full integer gap histogram agree. Nevertheless one tape has the Gilbreath wall 1 throughout, and the other first reaches 3 after a delay of exactly 9+8m, for any m≥0.

## Fixed seed, padding, and compensator

Use the fixed prefix
```
 2,3,5,7,11,13,17,19,23,31.
```
Append 37, then n=7+8m additional gaps of 6, and finally three gaps of 18. In the edited tape swap the 6 between 31 and 37 with the **last** 18. The changed labels are exactly the intermediate suffix translated by 12, followed by restoration of the final endpoint. The first two 18-gaps stay 18. Both late tails remain 1 mod 6; all earlier entries after 3 are units mod 6. This adds a real sieve constraint to the synthetic example, but not the full prime wheel: the run of gap six will eventually hit other prime divisors.

## Why the delay does not change under eight-step padding

As usual a right-edge state lists the newest label and the differences down its right edge. To append a gap d, start at d and fold it in order against the previous state after the newest label. The leading entries on the fixed prefix are all 1 after the initial 2.

At n=7 the two right-edge states, listed after their newest labels, are
```
 baseline  (6, 0^7,   2,0,2,2,2,2,2,0,1)
 edited    (6, 0^6,  12,2,4,2,2,2,2,2,0,1).
```
Here 0^b denotes b consecutive zeros. For both tapes, appending another gap of 6 leaves 6 at the front, inserts one additional zero, and sends the named tail s to (s₀,|s₁−s₀|,…). Each displayed tail has exact period eight under that map, and its last entry is 1 in all eight phases (see replay). The first seven padding appends, including the edited first gap of 18, also leave the wall at 1 by direct folding. This proves survival on every padded prefix.

At n=7 the three final baseline appends give (1,1,1); the corresponding edited appends give (1,3,1). Padding by another eight copies of gap 6 cannot change the first two output values, or the third **baseline** value. In the first gap-18 fold, an extra run of eight zeros gives eight extra copies of 12, since |18−6|=12. In the second, the new gap of 18 first meets the preceding gap of 18, giving 0. Across those extra copies of 12 it alternates between 0 and 12; eight additional positions return the same incoming value and add four occurrences of 12 to the new edge. In the third baseline fold, the segment with these four extra occurrences of 12 acts as an identity on the incoming value there: before it, the state is 0 or 12 from folding through the common beginning of the alternating 0/12 block. Thus the baseline donor step still gives 1 and the edited break still occurs at the second 18-gap. There were the first shifted append, n padding appends, and the first terminal gate prior to failure, giving delay n+2.

## Replay and scope

```js
function append(E,x) {
  let B=[x]; for(const y of E){x=Math.abs(x-y);B.push(x);} return B;
}
const wall=P=>{let E=[],W=[];for(const q of P){E=append(E,q);W.push(E.at(-1));}return W;};
const seed=[2,3,5,7,11,13,17,19,23,31];
const tails=[[2,0,2,2,2,2,2,0,1],[12,2,4,2,2,2,2,2,0,1]];
for(const s of tails){let v=s;for(let j=0;j<8;j++){if(v.at(-1)!==1)throw Error("tail wall");
 v=v.map((x,i)=>i?Math.abs(x-v[i-1]):x);}
 if(String(v)!==String(s))throw Error("period");}
for(let n=7;n<=519;n+=8){
 const P=[...seed,37,...Array.from({length:n},(_,i)=>43+6*i),55+6*n,73+6*n,91+6*n];
 const Q=P.map((x,i)=>x+(i>=10&&i<P.length-1?12:0));
 const gaps=t=>t.slice(1).map((x,i)=>x-t[i]).sort((a,b)=>a-b);
 const w=wall(Q),i=w.findIndex((x,i)=>i>0&&x!==1);
 if(String(gaps(P))!==String(gaps(Q))||Math.max(...gaps(Q))!==18||
 Q.some((x,i)=>x%12!==P[i]%12||(i>1&&x%3===0))||
 wall(P).slice(1).some(x=>x!==1)||i!==Q.length-2||w[i]!==3)throw Error("audit");
}
```

This extends the [finite histogram obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/efc149e204bfc7498308821db00e50d272a909b2/concepts/exact-vs-noisy-traces/gilbreath-leading-wall-gap-swap-histogram-obstruction.md) and complements the [close-swap cooling census](https://github.com/eliottcassidy2000/abstract-structures/blob/d1ec68da78da129389a775474e928222588e1c8e/concepts/exact-vs-noisy-traces/gilbreath-close-gap-swap-cooling-through-million.md): the two swapped gaps here are far apart. The [archived Pascal boundary trace](https://github.com/eliottcassidy2000/abstract-structures/blob/1a1b51a52ad370574e8705386062e029b10d3af0/abstract-concepts/gilbreath-two-boundary-trace-pascal-and-integral-carry.md) forgets exactly the sort of integer carry this period keeps. Likewise in the [marked Heisenberg packet comparison](https://github.com/eliottcassidy2000/math/blob/611508f8894c69c305c9443846c5ac251d30ce2c/research/hardy-heisenberg-marked-field-sharp-packet-budget.md), different coarse registers can retain the object while failing to calibrate the named comparison; that is a methodological connection, not a transfer of either theorem. This construction identifies missing information in bounded-gap plus small-wheel summaries; it makes no claim about the true consecutive-prime wall.
