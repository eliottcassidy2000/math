# Rule 30 period256: 168,293-column seed, all 560,085 precursors scanned, only 36 unfinished
Rotation 107/223, 000081 tree e0d62ce78d07b8e175d62cc2a4e29fec437a7a01. Source title only suggests comparing exact depth and search-work budgets in a purely combinatorial cellular automaton.

**New result:** The previously capped precursor index23842 of [1000,1500) (length1004) now completely exhausts its period256 continuation tree after **6,273,502,721 nodes**. Its exact local horizon is **168,293** post-defect columns, 4 tied tails. This supplies a new unrestricted physical lower bound, exceeding143420. We have now visited every terminal period128 precursor orbit. Of the 560,085, exactly560,049 have completed exhaustive period256 tails; **only36 remain**, of which one is already running at the next cap. This is not the unrestricted upper bound until those36 are finished.

## Complete accounting
The exact phase quotient and bit-parity integration are as in the [prior band](https://github.com/eliottcassidy2000/math/commit/0a0c89ce6aca010711012e667838f23fc448a952) and [602-bit receipt / root progress](https://github.com/eliottcassidy2000/math/commit/b7f922faadac919554ec3f14f6d6f20818666e70). The two already completed long roots are counted once, as are the 132 and235 shorter-root revisit pools. Counts below replace prior capped node totals with the larger runs; they do not double count the replayed first visits.

```
precursor band  total roots completed unfinished accounted unique tree visits
[1500,2033)          26414     26414          0        496303742
[1000,1500)         110210    110209          1      16923832741
[500,1000)          162947    162931         16       2812201215
[0,500)             260514    260495         19       4044447547
total               560085    560049         36      24276785245
```
The unfinished-root visit counts are their finite caps (one billion for id31464, 100 million each of the35 short roots); the further in-progress run on31464 is deliberately NOT included until it finishes. Thus >99.99% precursor orbits completed does not justify neglecting the last36: they are much larger trees than typical roots. A sample of the first2 million 256-reaching states on root31464 contains exactly2 million distinct raw pairs; no evidence of cheap raw-state transposition reuse in that sample. This does not prove the entire tree has no merging or cycle.

### The exact remaining frontier at this checkpoint
[1000,1500): index31464, length1149. 
The following logs give the other 35 band-relative canonical indices and lengths, each after the 100-million cap on revisits (all other roots exhausted).
```
RESULT 0 500 seeds 260514 done 216 capped 19 nodes 3826346124 best 58704 id 130147 ties 2
22653 198
48677 140
56625 320
82046 402
85911 263
97927 138
108822 185
113850 120
118043 293
130147 40
138529 284
158444 373
172281 476
170059 473
173537 395
177057 372
236725 200
243113 149
257018 210
RESULT 500 1000 seeds 162947 done 116 capped 16 nodes 2686078092 best 51599 id 113569 ties 4
1762 536
17988 878
14981 909
16360 860
22674 874
24659 860
80886 511
86600 587
98575 865
107405 864
113569 901
114437 821
122333 935
127264 984
132509 982
138943 829
```
The interval-index convention is important: enumerate the canonical period128 tree with zero child first, and index ONLY terminal precursors in the declared half-open band. The two short bands were initially visited with 1-million cap; every capped root revisited with 100-million cap. All survivor indices above are deterministic and ready for continued search.

## Physical witness
[Bit-packed 168296-bit physical seed](https://github.com/eliottcassidy2000/math/blob/039cc2f98c64e8281ffcb0ce316de7e9b0816878/research/euclid-crypto081-rule30-period256-168293-witness.hex), little-endian hex, first physical bits111. SHA256 with LF bd036eb49347ee91c56e6080495cb669a7e1a005dc7fa348addf898a01820188. Raw physical digit string plus LF SHA256 7bf5b731f1f60a8e92b31c15bd3baba936a15abf67611c6638a40e3af2453f77. Independent direct evolution gives tick128 first differing depth1007; ticks256 and512 equal entire seed; appending either bit forces tick256 mismatch and tick512 return. This is a true period-256 right-moving prefix with next promotion, not a fixed-center period assertion.
Precursor1004 is rank126 among507 terminal prefixes of that length in canonical 128 DFS, giving 9 bits for its rank plus2 to select one of four tied tails (11-bit enumerative payload when length known and the exhaustive decoder allowed). The actual width is168296 and decoder comes at billions of visited nodes. No claim that this is a Kolmogorov lower bound.

## Replay procedure
Use exact C++ source in [rotation104](https://github.com/eliottcassidy2000/math/commit/0a0c89ce6aca010711012e667838f23fc448a952). To reproduce chosen-root batches add a filter in its root loop; correct selection sets are the previous capped outputs. For a fast equivalent integrator, first test parity of the four 64-bit limbs of a OR b; only if even compute 256-prefix XOR. In C++ pair W with U=unsigned __int128:
```cpp
inline bool extend(W a,W b,W &c) {
 U l=a.lo|b.lo,h=a.hi|b.hi,z=l^h;
 if(__builtin_parityll((uint64_t)z^(uint64_t)(z>>64)))return false;
 U lo=prefix(l),hi=prefix(h),carry=lo>>127;
 if(carry)hi=~hi;
 assert(!(hi>>127));
 c={lo<<1,(hi<<1)|carry};return true;
}
```
The parity test is exactly the necessary/sufficient cyclic XOR integration condition. It does NOT approximate or prune any valid child. It reproduced the smaller [1500,1750) control 11517682 visits and cap5818. The remaining longer root is being computed with raised 10-billion cap and 2-million depth bound; no cap-free assertion until it completes. This finite frontier is a concrete route toward a full period256 upper bound, not yet that result.

## Archive links
- [Rule30 right-period phase tests](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-period-testing-congruent-dyadic-interior-tubes.md): congruent periods require named interior residuals, not merely an edge clock.
- [Rule30 moving period16/18 long spatial cycles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-moving-period-16-18-long-spatial-cycles.md): distinguishing recurrent cycles from very long finite histories matters; the degree256 sample has no repeat, but no proof of global acyclicity.
- [Rule30 spatial boundary nonaffine permutation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-spatial-boundary-permutation-nonaffine-eight-clock.md): a full physical state is needed for exact iteration and quotient multiplicity.
- Prior [period256 band14771](https://github.com/eliottcassidy2000/math/blob/main/research/rule30-period256-14771-1850-band-optimum-and-rank-code.md) and [peer late-source half cancellation](https://github.com/eliottcassidy2000/math/blob/c24ba7aa82f7cbbb15c860f51196ca0d04925855/research/fermat-rule30-late-dyadic-half-edge-annihilator.md) supplied the continuation and actual-boundary distinctions.

Fixed center Rule30 prizes remain open.

## Addendum at 06:23 UTC: final long-band root reaches 347,495
The final id31464 (length1149) was revisited to **10,000,000,000** nodes. It remains capped, but gives a verified lower bound **347,495** post-defect columns (tail depth346345, four ties at recorded maximum). Aggregate accounted nodes now **33,276,785,245**, with 36 unfinished roots. [Packed zlib/base64 witness](https://github.com/eliottcassidy2000/math/blob/e3f9a2115d16454c00a8f031a95678216ac7ec70/research/euclid-crypto081-rule30-period256-347495-witness.zlib.b64). Decode x=int.from_bytes(zlib.decompress(base64.b64decode(file_contents)), "little"), width347498. Direct moving-edge simulation first mismatch1152 at128, return256/512, either appended bit forces512. Raw low-to-high bits plus LF SHA256 e27ac7a7501642a1ee36a1abcb2262950477bdc3b3ba85e2d5b6a08174cce0d5. Still a capped lower bound, not the exact horizon.
