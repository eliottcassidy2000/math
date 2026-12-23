# Rule30 period256: verified 491949-column lower horizon from a different root

Rotation 115/223, 000089 tree 9f5f79a4782f4e3d2b2f618285943f87d5a05a26. Manifest title only, independent public finite cellular-automaton work.

## A different trunk overtakes the earlier maximum
Three short-root checkpoint scans have completed their latest budgets, not their full trees. Their current exact replay totals and physical witnesses are:

| root ID [500,1000) | precursor length | visits | known leaves | witness horizon | tied maximum so far |
|---|---:|---:|---:|---:|---:|
| 16360 | 860 | 10103592538 | 5051712879 | **491949** | 6 |
| 24659 | 860 | 10103115772 | 5051526888 | 384242 | 2 |
| 22674 | 874 | 10100943080 | 5050401845 | 310307 | 4 |

The 491949-column witness improves 410896 and is from a different period128 root altogether. All three independent actual physical tick tests succeeded: first128 mismatches at addresses863,863,877; at t256 the full prefix repeats; either next bit promotes exact period512. Full widths491952,384245,310310 with SHA256 of low-to-high bit string plus LF respectively:

* 71bddacf556283c45587bb8e47d23ac26ea7f7371882b5b9fdabbc97f6b45730
* 3af5c598da1ed5e2582ded6e70aedbc407e47f80f2228307dbf70bbca87d9d49
* ba1e0f12a7ebb04246e080c38e0847948483553c1202263779ca62a3443c4ab3

Updating the unique accounted visits by replacing the three old capped totals (5b,2392309781,5b, respectively), gives **101866994562** total accounted visits, with the other two unfinished roots still in process. Root22674's prior cap stopped below depth200000, hence its stop was the five-billion visit limit, not depth limit. Five roots remain unfinished overall. Their 20-billion continuation budgets are ongoing.

## New concrete receipt
The same 512-step lookahead race remains exact for the new root and a different 1024-split task. The new standalone generic decoder [source](https://github.com/eliottcassidy2000/math/blob/689ec705430aa38f2268abacb590116f4dc8cdb0/research/euclid-crypto089-rule30-named-root-receipt-decoder.cpp) takes arguments:

```text
490064 500 1000 16360 1024 736
```

They are target local length, precursor band bounds, band-local ID, split depth, and frontier task ID. Feed the following single 1870-bit receipt to stdin. The decoder regenerates the physical seed with no original checkpoint or seed, 240543156 calls, and the resulting width491952 ASCII bit string agrees byte-for-byte with the directly checked original. Independently run the direct tick verifier in [088](https://github.com/eliottcassidy2000/math/commit/9e0623eee94e03d973d28aa454fd57d3eb82c823).

```text
1110010000000100110101010001100011110000010100010110011101011011011111111011001010110110010001001000011101011101111101110100011111110010111011001001011011001110010000110000000011011100011000000110011111100010000001010100110001111010111000111010001100010001100010101110111011101010010101000100001100100111100000101001111101000000101010010001001100101001000001100100101101111100110101010000100011010101110000101100010110001011101000110000110011001100101101111011101110100100101110100010110111011001101011111000001101001101100101110100000001000111111011100001011110001011111101110010001100011001001011010010000110000000100100001111011100001100000010011010000111110001011101111010110111111110100100110111011110010110101010101111011000001001010001000110001101010001100001001100101100111101101110110000000011110111101001000001011101100111110101011101101010000101010100101111100011011110001101010010101011011110001101000101011001101101010100010011101001110010010000001101101000011011011101101000011001000100010100111111110000011100110111001111011101110000011100100000101111110010001110000011110010000010000110100010000111001101010111110011000001000111000111110001000010101110010111110011011100100011101010100001110100011011000101100101010100001011111101001101100010001010100010100111010100111101000011001011111000100010101100001110011100101010011111100010000100110010000110110000001000001011010000101011001111000101101010001110101111111011010101100100100111001111101001000101000100101001000001011001001111110101111111100101100011010011101111100001011100010010100001110110111111001000110101001111000111111100110111101101111100111111101000101100000101110001001110110000111000100100100001101010100001100100001011010100001111100010000110001111011111010011111100100011000000000101001110000100110001010011110010001001011110011000110100011111110110011100100110011010100000111111010000
```

Receipt SHA256 (LF included): 3060543f7835ade50382f7ac3d8519b5aa3969027534a7d45ac5e9a86ac805a8. Encoding:127084500 calls. The 1870 bits equal 234 rounded packed bytes before the named starting context/length metadata.

## Race comparison now complete
The independent legacy two-test loop also completed H512 for the previous 308896-bit path: **7079270546 calls** compared with the race's 149109358, a factor47.48 reduction, identical 1177-bit payload. The counterpart at H256 is1855366808 versus75706320. The speedup is a statement about a precisely measured tree search budget, not arbitrary computation complexity. Both decoders exhaust the same necessary branches, but the race omits deep positive searches after a negative sibling is certified.

## Archive roots / peer inspiration
* [Growing vacuum edge and quantitative near-period mismatch](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-near-period-mismatch-vacuum-window.md): an exact marked shift mismatch is different from overall center periodicity. The new physical witnesses record their first mismatch, not a claim about the stationary center.
* [Fixed pulse infinite phase obstruction and depth384 repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-fixed-pulse-infinite-phase-obstruction-depth384-repair.md): named phase collisions recur across depth. Here the band-local root and split task are essential parts of the receipt, not a generic seed.
* [Periodic tip synchronization chain](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-periodic-tip-synchronization-chain-all-depth.md): one finite factor can certify many descents subject to exact named marks. Our fixed H512 certifies each local branch of the reconstructed finite seed, but supplies no infinite uniform contraction.
* Peer odd circular Ducci maximal content multiplier n−2 for arbitrarily long finite chains and the prior Collatz long ascent both show why a long physical witness need not be infinite or furnish uniform rate control. The new 491949 witness likewise warns against mistaking all early tree completions for a global cap. Peer marked average layer theorem retains actual support capacities; the race retains the actual child subtrees.

No center prize solved. Next 090.
