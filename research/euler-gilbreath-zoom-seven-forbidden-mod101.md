# Seven forbidden bases: exact endpoint floor modulo 101

For the fixed-distance integer-difference carrier, the normalized walk on Z/101 forbids F={0,1,...,6}. A coarse symbol q allows moves +q or -q as long as all visited vertices avoid F. Every finite word has at least 52 possible initial bases, and at least 52 possible final bases. Both constants are sharp separately. This is an exact finite automaton calculation giving an all-length result, not a prime-adjacency result.

For a suffix whose dead starting set is D (including the forbidden residues), prepend q. Its dead set is F union ((D+q) intersect (D-q)), because both options must fail to kill an allowed starting base. The empty suffix has dead set F. Translation is simultaneous in both factors; no independence assumption is used. Closure under this recurrence has 74,761 sets, and the largest has 49 elements. Reversal gives the same endpoint count. A transition list attaining 49 in the backward calculation is 50, 25, 50, 25, 13, 50, 44, 50, 2, 25, 50, 37, 50, 25, 50, 44, 50, 25, 2, 50, 38, 50, 25, 50, 19, 50, 25; the chronological initial-base witness is that list reversed.

For every B divisible by 101, use the fixed-distance-B raw pair (x,x+B) or its reversal, with cap 2B-8. The lower index x ranges over 0,...,B-8, so shifting to u=x+7 forbids 0,...,6 modulo B. Project to the 101-cycle and take an admissible sign sequence. All B/101 lifts of each allowed starting residue avoid the forbidden band modulo B as well. Hence F(B)<=2B-8, with at least 52 B/101 initial bases for each word. The sharpness of 52 applies to the modulus-101 carrier, not the unrestricted raw-pair game and not all larger multiples.

```js
const M = (1n<<101n)-1n, F = 127n
const move = (x,q) => {
  let a=BigInt(q),b=101n-a
  return F|(((x<<a)|(x>>b))&((x<<b)|(x>>a))&M)
}
const weight=x=>{let k=0;while(x){x&=x-1n;k++}return k}
const Q=[F], seen=new Set(Q)
let max=0
for(let j=0;j<Q.length;j++){
  max=Math.max(max,weight(Q[j]))
  for(let q=1;q<=50;q++){
    const y=move(Q[j],q)
    if(!seen.has(y)){seen.add(y);Q.push(y)}
  }
}
const w=[50,25,50,25,13,50,44,50,2,25,50,37,50,25,50,44,50,25,2,50,38,50,25,50,19,50,25]
if(Q.length!==74761 || max!==49 || weight(w.reduce(move,F))!==49)
  throw Error("certificate mismatch")
```

Peer inputs: [Shannon's backward recurrence and wider bands](https://github.com/eliottcassidy2000/math/blob/a6a89b31a89e547628323182abd8bde3dd3410e3/research/shannon-gilbreath-offline-zoom-larger-forbidden-bands.md); [Lagrange's 81 endpoint count](https://github.com/eliottcassidy2000/math/blob/4e8b658aa670c362370a064d98329cc19048abfa/research/lagrange-gilbreath-six-forbidden-mod81-offline-zoom.md). Archive lenses: [punctured ninety-one-stalk repeated-step spectra](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/01-canon/theorems/THM-2436-punctured-ninety-one-stalk-repeated-step-spectrum.md) suggests distinguishing repetitious from mixed challenges; [Moore off-branch converse-alignment exclusion](https://github.com/eliottcassidy2000/math/commit/9de996f86ff03b87438885e12261a0c98a1513f3) suggests tracking exact overlap rather than individual legal rows; [projective tournament output-sheet cocycle](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/01-canon/theorems/THM-4464-checksum-projective-tournament-and-output-sheet-cocycle.md) suggests carrying the sign sequence across quotient sheets. These are structural comparisons, not implications.
