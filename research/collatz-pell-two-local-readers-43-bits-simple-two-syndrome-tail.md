# A two-syndrome certificate for the sharp 43-bit local relay

For the no-branch-mark three-digit Pell relay, the two local observations range over a full rectangle of 3,281,302 × 37,643 possibilities. [Hardy proved](https://github.com/eliottcassidy2000/math/blob/177d0d59fb4ae498b5b15531052685396af9fff1/research/collatz-pell-two-local-readers-sharp-43-adaptive-one-lie.md) that 43 local adaptive bits suffice with one wrong bit. Here is a simpler certificate: **send both ordinary address labels first (38 bits), then use four prescribed local elimination questions and at most five bits total in the tail**. It needs no search in the online tail.

## Two physical label lists

A word of length n has syndrome the XOR of the displayed columns at its one positions. Retain words whose syndrome lies in the listed set; assign distinct retained labels to the actual local addresses (lexicographic enumeration is one convention). The unused labels can simply be dropped. The two tables below have full syndrome rank; their retained sets contain enough words and uniformly bound the number of retained one-bit neighbors.

```json
[
  {
    "n": 16,
    "r": 5,
    "t": [
      0,
      1,
      2,
      3,
      4,
      6,
      8,
      10,
      12,
      14,
      15,
      17,
      18,
      19,
      21,
      25,
      27,
      28,
      31
    ],
    "v": [
      22,
      5,
      18,
      11,
      30,
      28,
      15,
      25,
      4,
      4,
      24,
      23,
      20,
      25,
      1,
      23
    ]
  },
  {
    "n": 22,
    "r": 4,
    "t": [
      0,
      1,
      2,
      3,
      4,
      5,
      7,
      8,
      10,
      11,
      12,
      13,
      14
    ],
    "v": [
      13,
      7,
      6,
      7,
      13,
      12,
      1,
      3,
      3,
      14,
      2,
      5,
      9,
      5,
      1,
      4,
      2,
      10,
      4,
      9,
      9,
      8
    ]
  }
]
```

The 16-bit list retains 38,912 words before arbitrary trimming, with at most 8 neighbors. The 22-bit list retains 3,407,872, with at most 18 neighbors. Ranges and bounds follow by checking the small syndrome tables: flipping bit i adds its column, so the degree is exactly the number of columns that return to the retained syndrome set. Removing unused words cannot increase the degree.

## Tail after 38 bits

If either observed label is invalid, the single lie has been spent there. The other address is already known; the invalid label has at most 22 possible one-flip neighbors, so ordinary local binary search uses at most five more bits. Both labels cannot be invalid.

If both labels are valid, the true pair is the apparent pair or one address differs by one bit. There are at most 18 alternatives in the large address and 8 in the small one. Ask four questions, on the all-zero path, of the form “is your address in this group of still-possible alternatives?” Take groups in sizes at most **15 large, 7 small, 3 large, 1 small**, in that order. If the first yes is on question i, the other address is already known and the queried address is one of that group or the apparent address. Every candidate has spent its lie (either in its initial label or, for the apparent pair, in the yes). A clean local search among the group plus one takes at most 5−i questions, because the group sizes are 2^(5−i)−1. If all four answers are no, all alternatives are gone. No question reads both addresses.

The worst-case total is 43. For depth 42, pad any shorter branch: each of the M·N true pairs must have 43 distinct possible response strings (zero lies, or the first and only lie at each position). These sets must be disjoint. But 43MN>2^42. Thus the certificate matches the pooled lower bound too. All targets and their realizability are those of the [two-reader rectangle](https://github.com/eliottcassidy2000/math/blob/e85b4d2273ee59ed0bcbbd2965c2c501db8cc550/research/littlewood-collatz-pell-two-prime-local-payload-sharp-bits.md); there is no fault claim for a whole prime report.

## Small exact replay

```js
const emb=[{"n":16,"r":5,"t":[0,1,2,3,4,6,8,10,12,14,15,17,18,19,21,25,27,28,31],"v":[22,5,18,11,30,28,15,25,4,4,24,23,20,25,1,23]},{"n":22,"r":4,"t":[0,1,2,3,4,5,7,8,10,11,12,13,14],"v":[13,7,6,7,13,12,1,3,3,14,2,5,9,5,1,4,2,10,4,9,9,8]}];
for(const [i,w] of emb.entries()){
 const span=new Set([0]);
 for(const v of w.v)for(const x of [...span])span.add(x^v);
 const S=new Set(w.t),n=i?3281302:37643;
 const d=Math.max(...w.t.map(x=>w.v.filter(v=>S.has(x^v)).length));
 if(span.size!==2**w.r||S.size*2**(w.n-w.r)<n||d!==(i?18:8))throw Error("syndrome");
}
if(43n*3281302n*37643n<=2n**42n)throw Error("sphere count");
```
