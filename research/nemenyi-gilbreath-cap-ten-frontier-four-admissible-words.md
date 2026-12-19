# The cap-ten depth-45 frontier has one silent vertex move

The [verified period-32 cutoff and enumerator](https://github.com/eliottcassidy2000/math/blob/965dadd5d9d6a0c42c7040b28b893b3055530209/research/gilbreath_gap_cap10_binary_entry_period32_20261213.md) leave 40 hot prime-offset paths with 46 gaps on the wheel through 19. Here is their complete further sieve and exact carry classification. “Admissible” means no prime modulus has every residue occupied, not actual occurrence on consecutive primes.

**Result.** Exactly four oriented offset tapes survive every prime congruence, two up to reversal. Both non-reflected tapes have span 292 and differ only by translating the single vertex 78 to 82:

    0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,(78 or 82),
    88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,
    208,210,220,228,238,240,250,252,256,262,270,276,280,282,292

Mod 23 alone rules out the other 36. No larger prime can rule out the four: check through 47, after which the prime is larger than the list. These four are the only possible gap tapes for actual height 2 at depth 45 with gaps capped at 10 above prime 47. Neither tape is claimed to occur on actual consecutive primes.

## The silent repair

Replacing 78 by 82 swaps two half-gaps (3,5) to (5,3). First-difference rows then differ only at index 13, where 0 changes to 2. In the second row the differing values have become two neighboring symbols (0,2) versus (2,0), between fixed neighbors 1 and 1. Both subwords have the same third row, since D(1,0,2,1)=D(1,2,0,1)=(1,2,1). Thus the full triangles coincide from row 3 onward, not merely at their final apex; the reflected pair does likewise. The edit preserves original parity because the gaps change by 4 (half-gaps by 2).

At the first all-even row, depth 27, both tapes cool in parity at the same time. The sole 3 just before the drop is at index 19 (index 0 after reversal). It is selected in the residual Pascal XOR, as depth 45 is 19 difference steps away from row 26. This ties the silent edit to the [marked carry readout](https://github.com/eliottcassidy2000/abstract-structures/blob/3503286cd11d72479f6b7819bc974a4e87fa78df/abstract-concepts/gilbreath-cap-ten-even-apex-finite-carry.md), rather than saying that equal parity forces an equal apex.

## Exact census replay

Run the linked period-32 enumerator at L=47 on wheel 19 (skip the wheel-17 branch), retaining absolute apex 2 and translating each returned vertex list by its first vertex. It emits 323,812 parity-compatible paths and 40 distinct hot offset tapes. To reproduce the refinement apply the following to those forty offset lists, with the positive half-gap array indexed from zero:

```js
const counts = {};
for (const x of hot) {
  let a = x.slice(1).map((v,i)=>(v-x[i])/2), previous, s=0;
  while(a.some(v=>v%2)) {
    previous=a;
    a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
    s++;
  }
  const marked=previous.flatMap((v,i)=>v===3?[i]:[]);
  const taps=marked.filter(i=>(i&(46-s))===i);
  const fails=[23,29,31,37,41,43,47].filter(p=>new Set(x.map(v=>v%p)).size===p);
  const key=JSON.stringify([s,marked,taps,fails]);
  counts[key]=(counts[key]||0)+1;
}
console.log(counts);
```

At first parity death 18 there are 32: four consecutive marks, at 3–6 or 22–25, with precisely one selected (4 or 24). All fail mod 23 and eight also fail mod 31. At first parity death 27 there are eight: one selected mark at 0,1,18, or 19, two of each. The tapes marked 1 or 18 fail mod 23; the remaining four are exactly the displayed pair and their reversals. In particular no other single-vertex move at this frontier survives all congruences except the displayed move and its mirror. The arithmetic gap between admissibility and occurrence is still a 47-prime problem.
