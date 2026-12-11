# Rule 30: a horizon-256 rim first disagrees at site 6228

Continue [Hadamard's spatial return graph](https://github.com/eliottcassidy2000/math/commit/b3c3a4853120c8c93209361e9a26e4d2124dd39d) past [Euler's exact horizon-128 cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1797026794891509). There is a seed whose first repeat is at \(r=2\), whose entire prefix on sites \(0,\ldots,6227\) returns after 256 steps, and whose **first** disagreement occurs at site 6228. The returning prefix has least period 256, not a repeatedly covered 128-clock. This is an exact lower-bound witness, not a maximum or an infinite returning rim.

Its first disagreement under each smaller power-of-two horizon is:

```text
2 3
4 4
8 6
16 7
32 14
64 16
128 127
256 6228
```

The search used the pair of 256-bit columns with rotations canonicalized by bitset intersection. A set of candidate rotations is initially all phases. For each read bit, intersect it with the phase positions giving zero if possible; otherwise retain the existing one phases. Read the first column before the second and stop once one phase remains. This uses no floating-point operations. The DFS retains two integration constants even if their quotient targets agree, and transports the recorded rotation along the witness to recover physical seed bits.

The companion [C++ replay](rule30_rim256_partial_quotient_dfs_replay_20261211.cpp) gives the witness with arguments \(\texttt{16000000 20261211}\). This partial exploration reaches 16,000,000 quotient states, and terminates at its state cap with no encountered back edge. It does not exclude a cycle elsewhere. The direct verification below needs no search or rotation quotient. The least significant bit is site zero.

```python
s = int(
    "b00d5981caa2c82e5a22bd21883d51ecf44f8806498561dc1d4f89474e605f248d8869822ec135fe0ea138437c34292d"
    "59e605a32c3c9c0cc7de3611e962343e4f4d459c45ddb4ec7df802d691e3947a94b58e3c32f785c2e7933d38bbe5a779"
    "8e0e35bc2476e2bd30edad5258359a0672406a4bb223cc89b0f9610ae1cd8610a71add7ac23907bf042e8770773e72fc"
    "66ef111bed0c63a4417c079e5963a0f8d31edff768222c58fba7be272f3458967eda1a1fcac610ba3077e2d943f45956"
    "efee116b0e832709d58f3fe4a13e5d330a481af72357669128ec97112888e83b0f754010d6b8778252fd5ba17a385a7b"
    "609e3127c46765f4ef1098d2d2877aa781bdff9a4590c8f96100491b5af9b8a19f5aec1b86b428a76746da7f8f612621"
    "27442b5a3fa245a79ffa403cc6eae54d6dc3316a3c6037eb32ea7e4d2675d41102bb33d437c2839eef2d169422ff812d"
    "811753105701b3b178643c6b22b11ad9b0aa37ed3402aa63992839c84ef35290c554e5f8631565d7d6e1c1a99f5b147a"
    "77b18ae5a779a412911ca485b71e62af408d421ccd16261d6244ffe39d4e58c9a8f0bdb2d1a3fb01d2ed7d57223b56f2"
    "030c013d347d117f5b7976e35731fef63e9943c9c44ee5205a6ac6ed975930d182455479a18ac770d8f967ae63fe9d24"
    "20f05c8c8a1318f4ce5fc94fe39b2e7c08e506e00512e44ee7d40c91cea70a62c8d00e5d48338d0aacdfb1c8ac1f54d1"
    "6fddd37474184c87569af80b6a44d1906f7b2c09c12d8610e2aaba107d6924312fedcf7a036730f666e696f6cbca79e7"
    "d930c599a2836a09b38ffd2d323205729446c475b2533e8b4d271c05a51da83804d42ad4e8e19bf3b503711de8afea83"
    "89976c67097b9c651bf5303e2d1135da09dcbaeba7cc2de001654fd45bc4102823c8db90695e4a9f0532208f7768c3fd"
    "97a6387da194c03b194b7e9aa4ab8bc48354d4e8364e715eac3f9c0ed39200775c1a01f7309f1f1abe1b8c9c8eea00d9"
    "dce23d4b8e89d22cbb12b41b9238b4a020cdef385253c8d981cf3e87f15af8d4c43e7d66e98699c8fb9dc50b36e6d4bc"
    "8835100a880464c01dc31"
, 16)

assert s.bit_length() == 6228 and (s & 15) == 1
mask = (1 << 6229) - 1
t = s
want = {2:3, 4:4, 8:6, 16:7, 32:14, 64:16, 128:127, 256:6228}
for h in range(1,257):
    t ^= ((t << 1) | (t << 2)) & mask
    if h in want:
        d = s ^ t
        assert (d & -d).bit_length() - 1 == want[h]
assert (s ^ t) == 1 << 6228
```
