# Aligned Gray subblocks: an external chord replaces the extra cross read

This follows the [matched clean-layer atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/07f76a6913948b573409cdcc9c672217ce35b8c5/abstract-concepts/matched-clean-layer-adaptive-threshold-repair.md) and [balanced diametric opening](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-diametric-arcs-two-batch-erasures.md). It uses the [parallel Gray-chord bank](https://github.com/eliottcassidy2000/math/blob/b7fe2a731ab9315fcd12d4ebbb78d9f28cbeb828/research/gilbreath-matched-gray-cycles-exact-parallel-repair.md) and the [strict parity surcharge](https://github.com/eliottcassidy2000/math/blob/31a75d20ef49f6383d45a66340ac7b10cd8bc6f9/research/gilbreath-gray-balanced-first-batch-strict-parity-surcharge.md).

**Result.** For N=32 sites with this fixed first panel, exactly 38 distinct aligned comparisons suffice and are necessary with two repair batches: 32 initial, then at most 2+4. More generally let L=N/2 and S>=8 be a proper dyadic divisor of L. Two repair batches need at most L/S+S/2 comparisons in the bad-syndrome branch. The good-syndrome branch needs three, within that budget.

Let t be the faulty edge in the bad layer. A cross read at position i has normalized answer gamma XOR [t<i]; a chord (i,j) within that layer reads [i<=t<j] when i<j. In repair batch one, cross-read at 0,S,2S,...,L-S; the zero read gives gamma and the rest identify the unique length-S block of suspect edges, starting at x.

Put H=S/2 and use local indices minus x. In repair batch two read the chords (i,S-1-i) for i=1,...,H-2, and (H,S-1). These are aligned by the reflected Gray identity: flipping one Gray bit reflects index within its aligned dyadic block. One more chord joins v=x+H-1 to L-1-v, in the *same* faulty layer but outside the known block. This one acts there as an exact threshold at H-1, up to a constant. None of these chords is a cycle edge: their ordinary index separation is odd and at least three, and none is the outer closing edge. The external chord uses the layer's highest Gray bit; the inner ones use lower bits.

The threshold splits the suspects into t-x in [0,H-2] or [H-1,S-1]. On the first interval, different t are separated by the successive starts i of the top-bit chords. On the second interval their successive ends H+1,...,S-2 give distinct one-off switches; the seam chord switches at H and S-1. These distinguish all suspects, because a return to the same word across a nonempty interval of switches would require crossing both seam switches and no one-off switch, which is impossible when H>=4. Thus S/2 final reads decode the identified block. For a *known* block, S/2 is also necessary in one batch: the S-1 internal transitions must each be hit by a query endpoint, with at most two transitions per query.

For N=32 use L=16, S=8. The prior strict parity surcharge with r=2 and log2(L)/r=2 gives the matching lower bound of six repair reads (even permitting repeats). This proves the equality for the prescribed panel, not for arbitrary first panels.

The attached finite replay is included here as portable JavaScript:

```js
for(let L=16;L<=4096;L*=2) for(let S=8;S<L;S*=2)
for(let x=0;x<L;x+=S) {
  const h=S/2,g=i=>i^(i>>1),v=x+h-1;
  const qs=[[v,L-1-v],[x+h,x+S-1]];
  for(let i=1;i<=h-2;i++)qs.push([x+i,x+S-1-i]);
  if(qs.length!==S/2)throw Error('budget');
  for(const [a,b] of qs){
    const d=g(a)^g(b),s=Math.abs(a-b);
    if(!d||(d&(d-1))||s===1||s===L-1)throw Error('not a fresh aligned edge');
  }
  const sig=new Set();
  for(let t=x;t<x+S;t++)sig.add(qs.map(([a,b])=>
    +(Math.min(a,b)<=t&&t<Math.max(a,b))).join(''));
  if(sig.size!==S)throw Error('collision');
}
```

A block of possible faults is not a block of permissible query endpoints. The external endpoint is what allows the known-half construction to turn the older parallel bank into a fresh, shorter second batch. This is a parity-tape repair theorem, not a prime-gap estimate or Gilbreath proof.
