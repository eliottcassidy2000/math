# Reader entropy is background-independent, even for disjoint Rule 30 images

[Riemann's six-step switch](https://github.com/eliottcassidy2000/math/commit/61b177e41048062cad25c95088dbb99cb0410530) from background 0x30 to 0x24 separates a language from its growth. There is an all-horizon entropy comparison without enumerating the subset graph. The two new winners have disjoint raw languages already at width three.

## A finite connector bounds the common rate

Fix a horizon P and d=2P−1. In the right-to-left scan of the consecutive fastest readers, let L_u(k) denote the length-k output language from a prescribed d-bit background u. Let B(k) be the cardinality of the union over all backgrounds. These count distinct output words, not compatible input words.

Every factor of a realizable word is realizable with some background. Thus B(k+l)≤B(k)B(l), and λ=lim B(k)^(1/k) exists. In the opposite direction take any two realizable words and choose one input history for each. After the first history, feed exactly d inputs to reset the raw shift register to the chosen start of the second. The connector's outputs need not be prescribed. Nevertheless different pairs produce different total output words: the first k and last l outputs recover the pair. Hence B(k+l+d)≥B(k)B(l).

Iterating with a fixed k gives B(k)≤λ^(k+d), while submultiplicativity gives B(k)≥λ^k. For any fixed u, use a d-bit connector to a suitable start for every desired word. Distinct target words give distinct extended outputs. Consequently for all u and k≥d,

    λ^(k−d) ≤ |L_u(k)| ≤ λ^(k+d).

The same bounds apply to any nonempty set of allowed backgrounds. Choosing a better background can change the count or the actual image, but cannot change the exponential rate at a fixed horizon. The log-count uncertainty about k log λ is bounded by d log λ, with no spectral gap hypothesis. This applies to any finite-memory reader whose raw suffix can be reset by freely choosing new inputs.

## A physical disjointness certificate at horizon six

For backgrounds 36 and 48 the shared one-bit word is 0 and the shared two-bit word is 00. There is no shared three-bit word. These languages are prefix-closed across lengths when read in scan order, so they are disjoint at every width ≥3. This includes all the reported widths at which either background wins.

The direct certificate evaluates physical updates, not the subset graph:

```js
const assert=require('node:assert/strict');
function direct(k,u){
 const out=new Set();
 for(let a=0;a<1<<k;a++){
   const x=(u<<k)|a;let y=x;
   for(let t=0;t<6;t++) y^=(y<<1)|(y<<2);
   const z=((x^y)>>>12)&((1<<k)-1);
   out.add(z.toString(2).padStart(k,'0'));
 }
 return out;
}
const common=k=>[...direct(k,36)].filter(w=>direct(k,48).has(w)).sort();
assert.deepEqual(common(1),['0']);
assert.deepEqual(common(2),['00']);
assert.deepEqual(common(3),[]);
```

The eventual maximizing background at P=6 remains a separate finite-state asymptotic question. A high capacity does not certify a particular output: that word must choose an actual compatible background.
