# The exact randomized cubic approximation error is 1/16

Hardy's [distance-two result](https://github.com/eliottcassidy2000/math/blob/8e00d08737697b106ad1171a96de234ca36629aa/research/hardy_cap14_quartic_truth_table_cubic_distance_two_20261214.md) minimizes the number of edits in one deterministic cubic. Fix either polarity of the required 47-word partial truth table on one of the eight optimal six-tap charts at 58 labels. Now privately draw a cubic from a distribution and minimize the largest probability of a wrong value at any fixed required word. The optimum on **every** chart is **1/16**.

**Lower bound.** A [dual four-flat](https://github.com/eliottcassidy2000/abstract-structures/blob/8161dbbee8913c08d8661269986d1d84fa58678a/abstract-concepts/gilbreath-quartic-obstruction-affine-four-flat-dual.md) supports sixteen constrained received words. The required table has odd sum there; every cubic has even sum. Every cubic thus errs at least once on the same sixteen words. Averaging any random choice of cubic gives a word with error probability at least 1/16.

**Upper bound.** On each chart there are sixteen *pairwise disjoint* error sets, three of size two and thirteen of size three. Each has the target syndrome in the quotient by restricted cubics, so correcting the required table on it yields an actual cubic (any extension works). Give the sixteen cubics equal probability. No received word is in more than one error set. The forty-five used addresses are distinct, and every selected set meets the displayed lower-bound support exactly once.

Nearest cubics alone cannot attain this probability. On every chart the four nearest edit pairs consist of two isolated pairs and two pairs sharing a word, all in disjoint groups. One word can receive the combined weight of the last group. The three group weights sum to one, so the nearest-only worst-case error is at least 1/3, attained by choosing one pair from each group uniformly. Thus deliberate three-edit cubics beat every mixture restricted to two-edit cubics. This is a private-randomness approximation to the *fixed required truth table*, not an exact cubic repair. If an adversary sees the draw before choosing the word, it can hit an error every time.

## Exact certificates

Each record is [tap bank, sixteen edit sets in received-mask notation, sixteen-word dual support]. Verify using [Hardy's replay](https://github.com/eliottcassidy2000/math/blob/8e00d08737697b106ad1171a96de234ca36629aa/research/hardy_cap14_quartic_truth_table_cubic_distance_two_20261214.md), which builds G (constrained received words), S (their unit edit syndromes), and target. Polarity does not matter because the constant polynomial is cubic.

```js
const certificates=[
[[30,32,36,132,136,140],[[0,16,20],[2,18,22],[12,13,29],[14,15,31],[5,17,21],[7,19,23],[8,9,24],[10,11,26],[32,48,52],[34,50],[44,45,61],[46,47],[37,49,53],[39,55],[40,41,56],[42,43,58]],[0,2,13,15,21,23,24,26,32,34,45,47,53,55,56,58]],
[[30,32,36,132,137,140],[[1,5,21],[2,6,18],[0,4,16],[3,7,23],[13,25,29],[10,26,30],[8,24,28],[15,27,31],[33,37,53],[34,50],[32,36,48],[39,55],[45,57,61],[42,58,62],[40,56,60],[59,63]],[1,2,4,7,25,26,28,31,33,34,36,39,57,58,60,63]],
[[30,32,34,132,138,140],[[1,5,17],[2,6,22],[11,27,31],[12,24,28],[3,7,19],[0,4,20],[9,25,29],[14,26,30],[33,37,49],[34,38],[43,59],[44,56,60],[35,39,51],[32,36,52],[41,57,61],[58,62]],[1,6,11,12,19,20,25,30,33,38,43,44,51,52,57,62]],
[[30,32,35,132,138,140],[[0,4,16],[1,5,21],[2,6,18],[3,7,23],[10,26,30],[15,27,31],[8,24,28],[13,25,29],[34,38],[35,39,55],[32,36,48],[33,37,53],[40,56,60],[45,57,61],[58,62],[47,63]],[0,1,6,7,26,27,28,29,34,35,36,37,56,57,62,63]],
[[32,34,36,132,138,140],[[0,2,18],[5,7,21],[11,25,27],[12,28,30],[1,3,19],[4,6,20],[10,24,26],[13,29,31],[33,35],[36,38,52],[42,56,58],[45,61],[32,34,50],[37,39,53],[57,59],[44,60,62]],[2,5,11,12,19,20,26,29,35,36,42,45,50,53,59,60]],
[[32,35,36,132,138,140],[[0,2,16],[5,7,23],[9,25,27],[14,28,30],[1,3,17],[4,6,22],[8,24,26],[15,29,31],[33,35],[36,38,54],[40,56,58],[47,63],[32,34,48],[37,39,55],[57,59],[46,60,62]],[2,5,9,14,17,22,26,29,35,36,40,47,48,55,59,60]],
[[30,32,36,136,138,140],[[0,8,12],[2,10,14],[5,9,13],[7,11,15],[20,21,29],[22,23,31],[16,17,24],[18,19,26],[32,40,44],[34,42],[37,41,45],[39,47],[52,53,61],[54,55],[48,49,56],[50,51,58]],[0,2,13,15,21,23,24,26,32,34,45,47,53,55,56,58]],
[[30,32,36,137,138,140],[[1,5,13],[2,6,10],[0,4,8],[3,7,15],[21,25,29],[18,26,30],[16,24,28],[23,27,31],[33,37,45],[34,42],[32,36,40],[39,47],[53,57,61],[50,58,62],[48,56,60],[59,63]],[1,2,4,7,25,26,28,31,33,34,36,39,57,58,60,63]]
];
```

Insert the following within the layout loop after S and target are formed, with the data above in scope. The verifier does not need an optimizer or any numerical rounding.

```js
const [_,edits,flat]=certificates.find(([V])=>V.join()===T.join());
A(edits.length===16 && new Set(edits.flat()).size===45);
A(edits.every(E=>E.every(x=>G.includes(x))));
for(const E of edits) {
  A(E.reduce((s,x)=>s^S[G.indexOf(x)],0n)===target);
  A(E.filter(x=>flat.includes(x)).length===1);
}
A(flat.length===16 && flat.every(x=>G.includes(x)));
for(const m of mon) A(flat.reduce((s,x)=>s^Number((x&m)===m),0)===0);
A(flat.reduce((s,x)=>s^color[x],0)===1);
```

The method is a packing/covering dictionary: an odd dual witness covers every compatible edit set, while a packing of disjoint compatible edits gives an optimal private mixture. This accounting is on received words, not on the original seven pairs or on prime-predecessor histories.
