# Four lies: 3-to-5 transition of the complementary-plane arithmetic code

Start from our [exact two-lie complementary-plane obstruction](https://github.com/eliottcassidy2000/math/blob/2351e6bc1c8a26da74b8804a181f9db67a8dcf45/research/gilbreath-two-lie-banks-complementary-plane-obstruction.md) and [Euler's three-lie Golay result](https://github.com/eliottcassidy2000/math/blob/ff1fdab5cec277ffd01e20f9ac4d777023b42294/research/gilbreath-folded-three-lie-exact-golay-shortening.md). Four wrong answers require distance nine. The row155 optimum is **19** fixed physical XOR reads, rather than the unrestricted lower bound 18, and rows160 and165 now have exact optima16 and9.

## The whole four-coordinate column grammar

Let an even binary linear code of dimension4, length4m, have all nonzero weights at least2m, where m>0. The generator columns are a multiset v in F2^4, with multiplicity f(v); let z=f(0). Write wt(x)=2m+2 e_x for nonzero x, e_x nonnegative integers. Summing the 15 nonzero weights gives
    sum_(x!=0) e_x = m-4z.
Fourier inversion of the column multiset gives, for every v,
    f(v) = z + (1/2)sum_(x!=0, x dot v=1) e_x.
Thus the complete classification is: choose z>=0 and a weighted multiset of nonzero vectors of mass m-4z whose vector XOR (counting multiplicities) vanishes. That is necessary by integrality, and sufficient: the right-hand side is nonnegative and integral, has total mass4m, and has the specified code weights by Fourier inversion. No additional geometric code classification is needed.

The 3-to-5 transition is literal. At m=3 there is exactly one GL4 type: a triangle of three distinct nonzero vectors with XOR0. At m=5, z=1 would leave mass1 and is impossible, hence z=0. There are exactly three GL4 types:
- a triangle plus a repeated atom from that same triangle: multiplicities 3,1,1; column profile 4 absent, 4 single, 8 doubled;
- a triangle plus a repeated atom outside its plane: column profile 2 absent, 8 single, 6 doubled;
- five distinct vectors summing to zero: they form a minimal five-circuit of rank4, since any proper dependence leaves an impossible singleton or distinct pair. Column profile 1 absent, 10 single, 5 doubled.

The last case is the true new higher-dimensional move. Its column signatures are exactly the even subsets of a five-set, with half their cardinality as multiplicity. This ties the prior 3-vertex (triangle) to 5-vertex split, repeated-prime atom budget and arithmetic tensor Fourier inversion together as actual algebra, not a numerical coincidence. Relative to two named complementary planes, the m=5 mass patterns number 693 before quotienting and 26 under GL2 x GL2 with optional shore swap: 525 triangle-plus-double patterns and 168 five-circuits. Those counts follow by enumerating the 35 lines in PG(3,2), 15 possible repeated atoms, and five-circuits (GL4 order20160 divided by 5!=168).

## Row155: forced length 19, attained

In the 20-word finite language at row155, the two complementary two-planes provide all differences in a 4-space. Any linear bank of distance9 must restrict to a dimension-four distance-nine code. The Griesmer lower bound is 9+5+3+2=19. The unrestricted sphere-code table only forces 18 (20 words at distance9); see [Brouwer's table](https://aeb.win.tue.nl/codes/binary-1.html). So the extra read comes from marked additive geometry.

At length19 extend parity to length20, distance10. The new column grammar at m=5 gives the exact possible local four-space frames. For the winning frame use e=(4:1,8:1,12:3) on F2^4 (triangle plus double inside the same plane; the coordinate labels identify the 4,8-shore). There are twenty columns with the indicated multiplicities. Hold the seven seed words of the complementary planes fixed. Search even 20-bit words of distance>=10 from those seven. The two remaining source relations require a three-word extension of one named existing vertex and a disjoint zero-XOR quadruple. The six free source basis directions are then a clique in the remaining candidate set. This produces an actual 20-word physical linear code with every pairwise distance>=10. Puncture one bit to obtain the 19-read bank. The explicit output words below independently certify the construction, so the extension search itself need not be trusted. The even length20 words before puncturing are:
```
0 640595 612665 670307 397265 355467 983295 707788 848112 408636 234858 632229 697242 792335 225941 367302 353132 444711 1048320 65535
```
Their minimum Hamming distance is10, and all four actual rank15 source circuits hold by their construction from the basis.

## Row160 and row165

The six row160 words are affinely independent. The lower bound16 is the known A(15,9)=4, equivalently A(16,10)=4. A direct balanced-cut construction has six rows and seventeen columns (distance10), then puncture one column. Take the following masks on six labels, with bit i of each integer marking vertex i:
    3,7,11,13,13,19,21,21,25,25,35,37,37,41,41,49,49.
Exactly one column is an unbalanced 2/4 split; the rest are 3/3 splits. Directly counting the cut distances proves its minimum10. Translate by the first row and puncture its first bit; the six length16 words in the bank below have minimum9. Row165 has two words and requires nine reads by repetition.

## Physical masks

The packing convention is the same as the [previous folded-word bank](https://github.com/eliottcassidy2000/math/blob/30dc391cfd597037512c9c86b2ae45e080dcc773/research/gilbreath-folded-wheel-optimal-actual-word-xor-banks.md): interleave bit planes 1,2,3 for the named variable block, then XOR each hexadecimal mask. All codewords are verified on the entire actual finite language. Equivalent distinct masks may incorporate known fixed bits if repeated logical checks are to be physically distinct.

### Depth155, 19 reads, [272,360)
```
200000000000000000000000000000000000001080000000000018000040000000
1202000000000008001040000002
200000000000000000000000000000000000001242000000000018000040000008
200000000000000000000000000000000000001042000001000008000000000000
1241000001000018001000000003
200000000000000000000000000000000000001003000001000000000000000008
128000000100001000100000000a
2000000000000000000000000000000000000000c000000000001000104000000a
200000000000000000000000000000000000000201000000000008000040000001
202000000000008001040000008
c3000000000010000000000008
42000001000010000040000003
200000000000000000000000000000000000000002000001000010001000000001
2000000000000000000000000000000000000002c0000001000010000000000000
280000001000010001000000009
2000000000000000000000000000000000000010c200000000000800100000000a
200000000000000000000000000000000000001280000000000008000000000002
1281000001000000000040000000
10c3000001000000001040000008
```
Output codes in original enumeration order:
```
0 320297 306332 335153 198632 177733 491647 353894 424056 204318 117429 316114 348621 396167 112970 183651 176566 222355 524160 32767
```

### Depth160, 16 reads, [267,318)
```
1000000000000000000000
8001000000000
40000000000000001000000000
40000000000000001000000000
1000000008001000000001
40001000000000001000000001
40001000000000001000000001
40000000000008000000000001
40000000000008000000000001
1000000008000000000001
40001000000000000000000001
40001000000000000000000001
40000000000008001000000001
40000000000008001000000001
40001000000008001000000000
40001000000008001000000000
```
Output codes in original enumeration order:
```
0 65004 62354 52849 15887 511
```

### Depth165, 9 reads, [267,268)
```
1
1
1
1
1
1
1
1
1
```
Output codes in original enumeration order:
```
0 511
```

One extra parity read handles a flagged erasure alongside four lies; puncturing proves the matching lower bound. The harder depths140,145,150 at four lies remain separate. The new exact code is conditional on the finite wheel language, not the infinite Gilbreath conjecture.