# One seven-site witness fixes the first defect facet on every wheel from 23 onward

The [pointwise two-deletion theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/9a4395e68d62897b584fbe25c68846c00c4f1a84/abstract-concepts/half-gap-wheel-defect-frontier-four-state-lap-transfer.md) bounds the gain by two selected gaps per defect, preserving even finite additive losses. Here the first facet is attained on *every primorial wheel through y>=23*, without computing its whole frontier.

In increasing order, the wheel through 23 has exactly the following survivors in [193,229]:
 
    193 197 199 211 223 227 229
     0   0   1   1   1   1   0     (0 means 1 mod 4).

The initial 0011 resets the greedy residue matcher for the periodic word 0011: every state now expects 0, and its last selected bit was 1. So 223 and 227 are skipped and 229 selected. Insert those two skipped sites. Instead of one bit (opposite) for the original gap, there are now three bits (same, same, opposite), against the target (opposite, same, opposite). This contributes exactly one defect and two additional selected gaps. The phase of the alternating target is unchanged after the block, since two gaps were added. This works even when the matcher's most recent selected 1 was 199 rather than 211. Start and end locations of a full recurrent turn do not have to move.

## All larger primorials

Let T be the period of the through-23 wheel with the mod-four marks kept, namely 2 times 23#. Translate the whole block by jT. In the larger wheel, every originally omitted site remains omitted. For every new prime p>23, the seven chosen sites exclude exactly seven values of j mod p: T is invertible mod p and the differences are even and smaller than 2p. CRT therefore gives exactly
 
    B_y = product over 23 < p <= y of (p-7)

successful copies of this *particular* translated block per larger marked wheel turn. Choose the period cut away from the block (or use repetitions of the wheel); different copies are disjoint, since the shifts differ by at least T. Each copy forces its own reset, and the insertions in any chosen subset coexist because the exiting target phase is unchanged. This gives a lower bound on capacity, not a count of all possible insertions.

Let a_y be the sharp zero-error long-run span per pair and L_y the number of pairs per marked turn. Every asymptotic defect ratio E/n between zero and B_y/(L_y+B_y) lies on the line S/n=a_y(1-E/n): attain rational mixtures by choosing which copies to modify over repeated turns and take limits. The upper obstruction S+a_y E >= a_y n-O_y(1) is the pointwise deletion theorem. On the 23-wheel, [the exact finite coefficient](https://github.com/eliottcassidy2000/math/blob/a7cd04c6ea0e5e9df79cbb755cae60e1b5a72306/research/hardy-gilbreath-alternating-half-gap-wheel-through-23-streaming.md) already gives the corresponding finite bound with its original intercept. This proves an initial straight segment; it does not determine its far endpoint, or assert any of the wheel strips are made of primes.

The finite certificate for the block is:
```js
const p=[3,5,7,11,13,17,19,23];
console.log(Array.from({length:19},(_,j)=>193+2*j)
  .filter(x=>p.every(q=>x%q!==0)));
// [193,197,199,211,223,227,229]
```
