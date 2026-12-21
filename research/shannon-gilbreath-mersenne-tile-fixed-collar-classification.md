# Mersenne tile theorem: exactly when a fixed apex collar exists

This generalizes [Hadamard's five-site exceptions and sparse failures](https://github.com/eliottcassidy2000/math/blob/3a43c8e0690a39ac520d48fdf006a48898f14bd2/research/hadamard-gilbreath-five-site-collar-no-fixed-length.md#exact-shortest-collar-and-sparse-failures), [three-site unique collar](https://github.com/eliottcassidy2000/math/blob/da1e2016741ab73ab8ad437c2b819385aef3feba/research/erdos-gilbreath-tiled-apex-unique-uniform-collar-length.md) and [twelve-clock Prouhet glue](https://github.com/eliottcassidy2000/math/blob/422d509b0ff6311826342372e09d897464d223e6/research/gilbreath-prouhet-uniform-unpadded-twelve-clock-minimal-glue.md).

For odd block length b>=5 put a=(b−1)/2. Use r blocks of b binary labels, with one independent middle mark at each address bi+a, and zeros elsewhere. Add a positive common drift s>=2 to make physical half-offsets increasing. Mark separations >=5 make the literal third row binary: each isolated 1 makes a second-row stencil 1,2,1 and no stencil touches another. Append c common zero labels; later rows remain binary. At depth d=br+c−1, the literal apex is balanced on the r independent marks iff some binary submask j of d is one of the middle addresses.

**Theorem. A fixed append length works at every r if and only if b=2^k−1 is Mersenne and c=1. Every other fixed length fails at infinitely many r.** This applies to composite odd b as well as primes.

Proof. Denote R=c−1 mod b, H=<2> in the units modulo b. Any chosen finite multiset of binary power residues in H can be realized by distinct arbitrarily high binary positions; hence d with that multiset can be arbitrarily large with d≡c−1, so r=(d−c+1)/b is a positive integer. For a middle address, its residue must be a and it must not exceed the final mark br−b+a=d−c−a.

* If 0<R<a, choose R powers congruent to 1. No subset has residue a.
* If a<R<b, choose 2R−b powers congruent to 2^(-1). After multiplying all residues by 2 the target is b−1, greater than 2R−b. Again no target submask.
* If R=a, use a powers congruent to 1. Only the full submask has residue a, and it is beyond the last mark.
* If R=0 and b is not Mersenne, choose the residues of the set bits of the ordinary binary expansion of b, all realized at distinct high positions. A subset has a residue between 0 and b given by a submask of b. The number a=b>>1 is a submask of b iff b's binary string is all ones: every set bit at position j+1 forces a set bit at j. Thus no subset has residue a for a non-Mersenne b.
* Let b=2^k−1 and c=1. Every binary power residue is one of 1,2,...,2^(k−1), and the nonempty multiset of set bits of d has sum 0 mod b. Merge two equal residues into the next power, wrapping 2^k to 1. Each merge reduces the number of atoms, preserves the total residue, and each atom keeps a disjoint subset of original bit addresses. The final nonempty set of distinct powers must be the full set, since its representative sum is positive and at most b and is 0 mod b. Choose its first k−1 atoms: their original bits give a submask of residue a, omitting the last atom. Since d=br, any such submask is a legal mark (its complement is congruent to a+1 and positive). This proves balanced literal apex for every r.
* Finally let b=2^k−1 and c≡1 mod b but c>1. Take one low bit at k−1 and k−1 arbitrarily high bits with residues 1,2,...,2^(k−2). The total residue is 0. The only submask with residue a is the sum of the high bits; its complement is exactly 2^(k−1)=a+1<c+a. So it lies beyond the final allowed mark. This gives infinitely many failures.

This is a literal arithmetic explanation for the contrast between tiling periods 5 and 7: 7 admits a closed cyclic carry of its entire binary residue set, not because it is prime. It also predicts the fixed one-cell repair at 15,31,63,... and its absence at 9,11,13,21,23,... . The user’s Mersenne/odd-cycle and Pythagorean binary-address themes fit this exact carry condition; it is not a statement about Fermat primes, Collatz convergence, or the actual Gilbreath wall.

## Exact universal adaptive collar

The maximum necessary shortest append length is always <=a. Put B=2^bitlength(a). If the low part l of N=br−1 modulo B is <=a, append a−l zeros so the first mark is a submask. Otherwise append B−1−l zeros (also <=a). For every b with −1∈<2> modulo b the bound a is sharp at arbitrarily large r: take N as a large single binary power congruent to −1 mod b, and N+c for c<a has that high bit plus only small submasks of c. To reach a one would need a low submask equal to a (high bit omitted) or a+1 (high bit included); neither fits. At Mersenne widths the maximum is instead exactly one, by the theorem and r=1.

For other b there is a finite exact reduction, rather than a search through bounded r. For c<=a, a submask of N+c with residue a is always an allowed selector: its complement has residue a+c in [a,b−1], hence at least a+c. Write N=B h+l. A failing N (no append) has at most b−2 set bits, since adding any unit residue grows every proper subset-sum set by at least one. Thus h has at most b−2 ones.

Let t be the number of trailing ones of h. At the next bit h has zero. The remaining high bits at positions >t have arbitrary finite multiplicities in the period ord_b(2). Each multiplicity pattern is realizable exactly by distinct positions beyond t, and all such placements give the same subset residues for h and h+1. In the h register keep the t low ones, in the h+1 register replace them by the single next bit. Maintain both subset-sum sets modulo b after multiplication by B, and the h residue; the required low l is uniquely determined by N≡−1 since B<b. For c=0,...,a the high register is h or h+1 depending on the one possible binary carry, and the low subset-sum set is computed directly. This enumerates all failing states, prunes any containing a high-register target, and proves the exact maximum shortest repair. It is not a bounded-width extrapolation.

The resulting mixed cases:
```json
[
  {
    "b": 7,
    "cap": 1,
    "proof": "Mersenne"
  },
  {
    "b": 15,
    "cap": 1,
    "proof": "Mersenne"
  },
  {
    "b": 21,
    "a": 10,
    "B": 16,
    "max": 6,
    "witness": {
      "N": "1028",
      "r": "49",
      "t": 0,
      "counts": [
        1,
        0,
        0,
        0,
        0,
        0
      ],
      "l": 4
    },
    "visits": 1694,
    "hist": [
      0,
      605,
      10,
      0,
      0,
      0,
      20,
      0,
      0,
      0,
      0
    ]
  },
  {
    "b": 23,
    "a": 11,
    "B": 16,
    "max": 7,
    "witness": {
      "N": "68",
      "r": "3",
      "t": 0,
      "counts": [
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0
      ],
      "l": 4
    },
    "visits": 9286,
    "hist": [
      0,
      3300,
      251,
      2,
      0,
      56,
      0,
      12,
      0,
      0,
      0,
      0
    ]
  },
  {
    "b": 31,
    "cap": 1,
    "proof": "Mersenne"
  },
  {
    "b": 35,
    "a": 17,
    "B": 32,
    "max": 15,
    "witness": {
      "N": "131074",
      "r": "3745",
      "t": 0,
      "counts": [
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0
      ],
      "l": 2
    },
    "visits": 50104,
    "hist": [
      0,
      13097,
      886,
      1720,
      32,
      122,
      554,
      0,
      0,
      180,
      0,
      0,
      42,
      0,
      0,
      8,
      0,
      0
    ]
  },
  {
    "b": 39,
    "a": 19,
    "B": 32,
    "max": 13,
    "witness": {
      "N": "131078",
      "r": "3361",
      "t": 0,
      "counts": [
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0
      ],
      "l": 6
    },
    "visits": 83614,
    "hist": [
      0,
      24032,
      320,
      607,
      0,
      0,
      502,
      0,
      0,
      0,
      0,
      0,
      0,
      44,
      0,
      0,
      0,
      0,
      0,
      0
    ]
  },
  {
    "b": 45,
    "a": 22,
    "B": 32,
    "max": 16,
    "witness": {
      "N": "134",
      "r": "3",
      "t": 0,
      "counts": [
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0
      ],
      "l": 6
    },
    "visits": 101072,
    "hist": [
      0,
      20133,
      2927,
      785,
      4,
      240,
      0,
      0,
      0,
      228,
      188,
      0,
      60,
      0,
      0,
      0,
      20,
      0,
      0,
      0,
      0,
      0,
      0
    ]
  },
  {
    "b": 47,
    "a": 23,
    "B": 32,
    "max": 19,
    "witness": {
      "N": "516",
      "r": "11",
      "t": 0,
      "counts": [
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0
      ],
      "l": 4
    },
    "visits": 2746610,
    "hist": [
      0,
      744927,
      30337,
      5975,
      10199,
      1443,
      862,
      2,
      510,
      1560,
      0,
      221,
      0,
      119,
      170,
      0,
      0,
      0,
      0,
      12,
      0,
      0,
      0,
      0
    ]
  },
  {
    "b": 49,
    "a": 24,
    "B": 32,
    "max": 22,
    "witness": {
      "N": "131074",
      "r": "2675",
      "t": 0,
      "counts": [
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0
      ],
      "l": 2
    },
    "visits": 1793867,
    "hist": [
      0,
      343431,
      44307,
      17658,
      8968,
      5391,
      2852,
      2706,
      1472,
      985,
      960,
      256,
      306,
      316,
      124,
      94,
      72,
      26,
      0,
      28,
      10,
      0,
      4,
      0,
      0
    ]
  },
  {
    "b": 51,
    "a": 25,
    "B": 32,
    "max": 7,
    "witness": {
      "N": "8210",
      "r": "161",
      "t": 0,
      "counts": [
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0
      ],
      "l": 18
    },
    "visits": 86560,
    "hist": [
      0,
      20942,
      0,
      0,
      168,
      0,
      0,
      646,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0
    ]
  },
  {
    "b": 55,
    "a": 27,
    "B": 32,
    "max": 25,
    "witness": {
      "N": "8194",
      "r": "149",
      "t": 0,
      "counts": [
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0
      ],
      "l": 2
    },
    "visits": 2892133,
    "hist": [
      0,
      718973,
      21349,
      8000,
      17370,
      3640,
      1020,
      4798,
      8,
      449,
      2154,
      0,
      0,
      736,
      0,
      0,
      352,
      0,
      0,
      76,
      0,
      0,
      28,
      0,
      0,
      4,
      0,
      0
    ]
  },
  {
    "b": 57,
    "cap": 28,
    "proof": "minus-one power"
  },
  {
    "b": 63,
    "cap": 1,
    "proof": "Mersenne"
  }
]
```
For example b=21 requires at most six (attained at r=49), b=23 at most seven (attained at r=3), and b=51 at most seven (attained at r=161), dramatically below its a=25 trivial bound. Witness depths are given in the data. All widths for which −1∈H have a sharp bound a; Mersennes have sharp bound one.

## Exact polynomial density of zero-padding failures

For any odd b let h=ord_b(2). Count depths N<2^(hK) with N≡−1 mod b and no target subset a. They are characterized by a finite multiset of power residues in H with total −1 and target a missing. Since every residue in H is a unit, the subset-sum set grows by at least one with each additional residue until full; there are at most b−2 bits in a failure. Thus the count is the exact polynomial
    Σ_(failing multiplicity vectors c) ∏_(j=0)^(h−1) binom(K,c_j).
It has degree exactly b−2 for *every odd b*, since b−2 copies of 2^(-1) give total −1 and omit just a.

All maximal failing multisets have an exact classification. A missing target after b−2 insertions forces every growth to be one in every order. Put any pair first: two summands must coincide or be antipodal, or their four distinct subset sums would grow by two. Hence the entire multiset consists of q and −q for a single antipodal class of units. With l negative copies, the missing residue is −q(l+1), and total −1 forces 2q(l+1)=1 mod b. This determines l uniquely in [0,b−2].
* If −1∈H, each of the h/2 antipodal pairs yields one maximal failure vector; their leading polynomial coefficients are reciprocal products l!(b−2−l)!.
* Otherwise only one maximal vector occurs: b−2 equal copies of 2^(-1). In particular for Mersenne b>=7 the leading term is K^(b−2)/(b−2)!.

The finite count by support-size (histogram of multiplicity vectors, not depths) through b=31 follows; the exact depth polynomial is recovered by weighting each vector with its binomial product, as above.
```json
[{"b":5,"rs":[1,2,4,3],"hist":[0,1,1,2],"max":3,"visit":10},{"b":7,"rs":[1,2,4],"hist":[0,0,1,2,1,1],"max":5,"visit":18},{"b":9,"rs":[1,2,4,8,7,5],"hist":[0,1,1,4,6,6,4,3],"max":7,"visit":94},{"b":11,"rs":[1,2,4,8,5,10,9,7,3,6],"hist":[0,1,4,15,30,42,30,20,8,5],"max":9,"visit":592},{"b":13,"rs":[1,2,4,8,3,6,12,11,9,5,10,7],"hist":[0,1,5,22,56,99,96,73,42,26,10,6],"max":11,"visit":1815},{"b":15,"rs":[1,2,4,8],"hist":[0,0,0,1,3,4,5,6,4,3,3,2,1,1],"max":13,"visit":204},{"b":17,"rs":[1,2,4,8,16,15,13,9],"hist":[0,1,1,5,10,20,30,37,41,39,30,24,18,10,6,4],"max":15,"visit":1646},{"b":19,"rs":[1,2,4,8,16,13,7,14,9,18,17,15,11,3,6,12,5,10],"hist":[0,1,8,51,210,612,1086,1222,1040,815,572,396,242,151,78,44,16,9],"max":17,"visit":32920},{"b":21,"rs":[1,2,4,8,16,11],"hist":[0,0,1,3,5,8,11,15,14,13,13,10,7,6,4,3,3,2,1,1],"max":19,"visit":936},{"b":23,"rs":[1,2,4,8,16,9,18,13,3,6,12],"hist":[0,0,3,13,38,92,152,180,158,127,95,72,50,37,25,18,11,8,4,3,1,1],"max":21,"visit":7749},{"b":25,"rs":[1,2,4,8,16,7,14,3,6,12,24,23,21,17,9,18,11,22,19,13],"hist":[0,1,7,54,256,930,2248,3695,4374,4410,4002,3385,2694,2059,1492,1057,705,462,283,169,92,50,18,10],"max":23,"visit":197096},{"b":27,"rs":[1,2,4,8,16,5,10,20,13,26,25,23,19,11,22,17,7,14],"hist":[0,1,4,40,160,568,1362,2252,2653,2598,2291,2017,1731,1421,1121,885,653,469,337,230,143,98,57,30,16,9],"max":25,"visit":145769},{"b":29,"rs":[1,2,4,8,16,3,6,12,24,19,9,18,7,14,28,27,25,21,13,26,23,17,5,10,20,11,22,15],"hist":[0,1,13,126,840,4095,13332,26489,33410,33630,30881,26911,22208,17650,13420,9958,7084,4956,3310,2190,1362,851,482,281,138,74,26,14],"max":27,"visit":1555817},{"b":31,"rs":[1,2,4,8,16],"hist":[0,0,0,0,1,4,7,11,17,21,22,24,25,24,23,21,18,16,13,12,11,8,7,6,4,3,3,2,1,1],"max":29,"visit":3184}]
```
This specializes to the four multisets for b=5, gives a polynomially sparse exceptional set at every fixed b, and explains why a fixed collar can fail infinitely often while doing nothing succeeds with density one.

Conceptual links: [Ferrers three-sheet addresses](https://github.com/eliottcassidy2000/math/blob/5c7e086411ca395e317cae355ae95fe07c4c63cc/research/eight-plane-zeckendorf-ferrers-three-sheet-addresses.md), [mod-four Pascal carry tensor](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_gilbreath_mod_four_pascal_carry_tensor.md), and [the cyclic period obstruction](https://github.com/eliottcassidy2000/math/blob/422d509b0ff6311826342372e09d897464d223e6/research/gilbreath-prouhet-uniform-unpadded-twelve-clock-minimal-glue.md) all retain the named atoms when a coarse residue cycles. Here the exact criterion comes from binary carry modulo a Mersenne, and it includes nonprime 15 and 63 rather than relying on primality. Actual consecutive-prime realization of these carriers remains separate.
