# Two adjacent Rule 90-style xor stencils: optimal distance six from nine flags

This is a fixed-query readout theorem for a named binary flag tape. It is not a bound on prime runs or a new prime-prefix verification. It fits the atlas's distinction between [noise in the true observation layer](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces), actual joint legal moves, and invariants of a marked clock that survive forgetting marks. The preceding [all-clock trellis note](https://github.com/eliottcassidy2000/math/blob/5d7ab5bb692b38e09ccfe925f3bd9d5041025ed2/research/weil-gilbreath-three-local-tail-biting-distance-all-clock-lengths.md) proved distance six from thirteen flags using a wider memory; the [all-lengths distance-seven/eight result](https://github.com/eliottcassidy2000/math/blob/9a5848fba28263fd902363ab51d3f37856d4488d/research/gilbreath-three-local-nonsystematic-distance-seven-eight-all-lengths.md) treats the stronger distances. A shorter stencil gives a direct proof down to nine flags.

For every cyclic tape of length m ≥ 9, take the two banks A_i=x_i⊕x_(i−1)⊕x_(i−2) and B_i=x_i⊕x_(i−1)⊕x_(i−3). These are 2m distinct queries of width exactly three. The two patterns have different circular gap multisets {1,1,m−2} and {1,2,m−3}; neither pattern has a nontrivial translation stabilizer because its long gap is unique. Every one-bit difference has output weight six; the same lower bound for arbitrary width-three banks follows by counting flag/check incidences.

## Proof

The sum of the two output weights is even, since each bank preserves total parity. The bitwise difference is exactly the shifted transition tape x_(i−2)⊕x_(i−3). Hence the sum of weights is T+2J, where T is the number of circular transitions and J the number of positions where both outputs are one. A counterexample has T+2J≤4. A constant nonzero tape has weight 2m, so only T=2 or T=4 matters.

* One run of ones: J≤1; a run of length a contributes at least max(0,a−3) to J. Thus a≤4. Cap the intervening zero run at four, since deleting zeros beyond the first four preserves all nonzero outputs (the stencils have memory three). The only surviving short nonconstant shapes (a,zero-run), excluding total lengths below four that cannot occur after truncation of a longer word, are (2,2),(3,1),(3,2),(4,1). No surviving zero run has length four, so none can be inflated.
* Two runs of ones: J=0, so each has length at most three. Again cap both zero runs at four. Check 3²·4² tuples. No survivor has a capped zero run of length four, and the largest surviving effective length is eight. Thus none comes from m≥9.

This gives distance exactly six at every m≥9; the argument has four bits of spatial memory including the current bit and never needs to enumerate 2^m tapes. The cutoff is sharp for these stencils: 11101110 has response weight four at m=8. This is a statement about this bank at eight, not a lower bound for every bank there.

## Distance five at nine flags

Puncture any one query from the eighteen-query distance-six bank. Seventeen queries suffice, and sixteen cannot: 512 disjoint radius-two Hamming balls in a 16-bit cube would require 512·(1+16+120)=70,144 slots, exceeding 65,536. The same packing obstruction at ten flags already excludes the naive incidence budget of seventeen: 1,024·(1+17+136)>2^17. Nineteen works there by puncturing one query of the twenty-query bank; eighteen remains undecided here.

## Reproduce the bounded shape check

```python
from itertools import product

def word(*lengths):
    return [i % 2 ^ 1 for i, n in enumerate(lengths) for _ in range(n)]

def w(x):
    return sum((v ^ x[i-1] ^ x[i-2]) + (v ^ x[i-1] ^ x[i-3])
               for i, v in enumerate(x))

one = [z for z in product(range(1,5), repeat=2) if sum(z)>=4 and w(word(*z))<=4]
two = [(a,b,c,d) for a,c in product(range(1,4),repeat=2)
                 for b,d in product(range(1,5),repeat=2) if w(word(a,b,c,d))<=4]
assert one == [(2,2),(3,1),(3,2),(4,1)]
assert len(two) == 13 and max(map(sum,two)) == 8
assert all(b < 4 and d < 4 for a,b,c,d in two)
assert w(word(3,1,3,1)) == 4
```

## Two nonzero residue-class punctures at distance five

The incidence bound is also attained at m=14 (24 queries) and m=26 (44 queries). Write C(a,b)_i=x_i⊕x_(i−a)⊕x_(i−b); the removed indices below are zero-based within their own bank. All remaining queries have width three and distinct support.

| m | Bank A | A removed | Bank B | B removed | Weight-five words |
|--:|:--|:--|:--|:--|--:|
|14|C(1,3)|0,7|C(1,5)|3,10|48|
|26|C(1,3)|none|C(4,9)|0,1,2,3,13,14,15,16|26|

For exact replay, encode the tape as an m-bit integer x and C(a,b) as x xor rot(x,a) xor rot(x,b), with rot a circular left rotation. For each nonzero x, clear the separately listed bits from the two answers and add their population counts. Exhaustive verification gives minima 5 and the displayed multiplicities. These two sizes do not settle the remaining nonzero residue classes.
