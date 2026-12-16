# The central Gilbreath mark sees the whole intersection or none of it

The [single-pulse result](https://github.com/eliottcassidy2000/math/blob/6546da92a0c8cd97f6e02f0fa3066f141f596331/research/gilbreath-three-mark-single-pulse-sharp-query-budget.md) identifies the hidden addresses by subtracting one Lucas support from another, and counts two infinite families. There is a closed formula at **every scale**. The missing operation is an ordinary binary carry in the *translation* of the central support, not another parity fold.

Fix s≥1. Write v⊑w for bitwise submask inclusion. In the half-gap tape with positions 0 through 3s, define the apex support P={v:v⊑3s} and the central support C={s+j:j⊑s}. Then

- If s has no adjacent 1 digits in binary, **C is contained in P**.
- If s has adjacent 1 digits, **C and P are disjoint**.

There is no partial overlap. In particular the exact number of single-pulse addresses hidden from the two endpoint marks and central mark, but affecting the apex, is
```
2^popcount(3s) − 2 − ((s & (s>>1)) == 0 ? 2^popcount(s) : 0).
```
When s has no adjacent ones, popcount(3s)=2 popcount(s) because addition of s and 2s is carry-free. The count is then 4^popcount(s)−2−2^popcount(s).

## Carry proof

For j⊑s the integer s−j is its complement within s, so it is also a submask. Put x=s+j and y=s+(s−j). The claim x⊑3s is equivalent to x and y having disjoint bits: their sum is 3s, and subtraction of a submask requires no borrow.

Each set digit of s contributes local values 1 and 2, in one order, to the raw binary addition that forms x and y. Zero digits contribute 0 to both. If set digits are isolated, the doubled contribution can occupy the next position without meeting a contribution from any other set digit. No two bits of x and y overlap.

Otherwise read from least to most significant and take the first run with at least two consecutive ones. There are no incoming local carries at its first digit: all earlier ones are isolated and followed by zeros. The first digit sends a carry to exactly one of x or y. At the second digit, the only way to avoid a common set bit is for the side with an incoming carry to get contribution 1 and the other side contribution 2. In that case the two local sums both equal 2, so **both sides now carry**. At any further set digit, local sums 2 and 3 continue both carries. At the first zero above this run, both sides receive a 1 from the carry, yielding a common set bit. This proves disjointness for every j⊑s, regardless of choices.

## The exact direct-read cost holds for any two-value tape

Let each half-gap be A or A+T for fixed A,T>0, endpoints A, and central depth-s absolute difference zero. On this alphabet the first absolute-difference row equals T times XOR of successive labels b_i, with b_i=(a_i−A)/T. Further difference rows continue the same XOR rule. The two readouts are therefore parity on P and C, respectively. This is [Wolfram's single-pulse Pascal mechanism](https://files.wolframcdn.com/pub/www.stephenwolfram.com/pdf/statistical-mechanics-cellular-automata.pdf#page=6) extended by linearity on the binary alphabet, not a signed replacement for general absolute differences.

If C⊂P, its known zero parity lets the detector read just the apex support outside C and the endpoints. If C∩P is empty, the detector must read the entire interior apex support. In either case a pulse at any unread site of that indicated set can defeat the all-constant transcript. Thus the same sharp formula is the minimum worst-case number of **additional individual coordinate reads** for *arbitrarily many pulses*, even with feedback. A pooled XOR is a different measurement and can be much cheaper. At dyadic s the formula is zero: every two-value tape has zero apex under the three marks. The [dyadic three-mark failures](https://github.com/eliottcassidy2000/math/blob/0b66e96af18f59ac2e816ee617e3cb086ac61b66/research/gilbreath-three-marks-all-scales-minimal-sparse-counterexamples.md) really need a richer alphabet there, not just two or more binary pulses.

All the binary tapes used in these adversaries can share a legal offset wheel: choose A and T divisible by every prime at most 3s+2. There are 3s+2 vertices, so every larger prime has a missing residue without any further condition. This is admissible offset geometry, not a realization by consecutive primes.

## Rare helpful scales, bounded mean saving

For m binary digits, exactly F_(m+2) digit strings, including zero, have no adjacent ones (F_0=0,F_1=1). Of weight r there are binom(m−r+1,r). Equivalently these are independent sets in a path on m digit sites. The central mark therefore helps only on a proportion of order (phi/2)^m of scales in [1,2^m). Yet the **sum** of saved individual reads there is
```
[2^(m+2) − (−1)^m]/3 − 1.
```
Indeed weighting each isolated selected digit by 2 gives Z_m=Z_(m−1)+2Z_(m−2), with Z_0=1 and Z_1=3. Remove the weight-one zero string. The mean saving tends to 4/3; it is sustained by rare scales where the helpful support is large. The [Lucas parity query card](https://github.com/eliottcassidy2000/abstract-structures/commit/c8db9900b582cac22111a3daa607fd84ae3b2dbc) uses the lowest paired bit to cancel prefixes; the [punctured-band card](https://github.com/eliottcassidy2000/abstract-structures/commit/86be2f891b59ac3e22de9001411ac86fabcf8ee4) separates a geometric obstruction from a parity obstruction. Here paired carries decide whether two actual supports meet at all.

## Replay

```js
const pop=n=>{let z=0;for(;n;n&=n-1)z++;return z};
let saved=0;
for(let s=1;s<32768;s++){
  let q=0;
  for(let j=s;;j=(j-1)&s){
    const v=s+j;
    if((v&(3*s))===v)q++;
    if(!j)break;
  }
  const pred=(s&(s>>1))?0:2**pop(s);
  if(q!==pred)throw Error([s,q,pred]);
  saved+=q;
}
if(saved!==43690)throw Error(saved);
```
