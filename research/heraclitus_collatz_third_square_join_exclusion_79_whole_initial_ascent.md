# Third fresh Collatz square join excluded through 79 inverses on the fixed initial ascent

The genuine (32,32) pair survives. For that fixed pair and each rung k≥7, **no third fresh raw-square join from a smaller positive source occurs anywhere on its initial repeated-110 ascent through reverse length 79**. No modular-table seam is assumed. This closes the only missing landing (4) at length 79; [landing 5](https://github.com/eliottcassidy2000/math/blob/c555a67a59a2ec3f92e32823201b5240490b5cb8/research/collatz-landing-five-excluded-through-86.md) and the [later landings](https://github.com/eliottcassidy2000/math/blob/785cae276a445de7bd798f9751038a98e9ed9a19/research/collatz-third-join-exclusion-76-away-from-landing-four.md) are already covered through 86. The [whole-ascent length-78 proof](https://github.com/eliottcassidy2000/math/blob/1e591d766e099b20d6b6b403d1a0ffce51a67e9d/research/collatz-third-square-join-exclusion-76-suffix-height-quotient.md) supplies its lower lengths, the suffix-height quotient and the arithmetic of the marked landing. This is a bounded statement on named arms, not a general Collatz descent theorem.

## Exact census, landing 4 and length 79

| Gate | Count |
|---|---:|
| Terminal rows reached by suffix-height search | 3,184,782,192 |
| Terminal suffix mask passes | 3,184,599,204 |
| Exact dyadic passes | 3,184,598,542 |
| Shared small-prime mask survivors | 49,982 |
| Requiring the full linked-phase verifier after the other tests | 140 |
| Unresolved | 0 |

The 49,982 emitted records have odd-inverse counts 51 through 57, respectively occurring 22,574 / 18,858 / 6,205 / 1,700 / 518 / 104 / 23 times. The emitted TSV SHA-256 is `677a68355e7ab40ace57c09286fc2b22d27f02743db243250d125502ff5b03ee`. The linked replay's final phase tests use primes at most 9,137. Counts describe candidate words, not actual third seeds.

## Width changes are exact, not wrapped arithmetic

For length 79 extending the old signed 128-bit scanner by only widening its arrays is unsafe: some tabulated slope products could use 16·3^78 before their prefixes are checked. Use the integer division comparisons below. At this landing the first inverse is even. The next inverse cannot be odd: its candidate c is −29≡1 mod 3, while the marked ternary class requires 0 mod 3 at that position (the target contains the factor A=27). Consequently at most 77 of the 79 steps are odd; 27(2^79+3^77)<2^127 makes the raw coefficient ca safe. The magnitude of the negative reverse offset c is bounded by 14·2^78 + 2^(78−h)(3^h−2^h): for fixed h the sum of the signed odd contributions is largest when those h odds occupy the earliest available positions. Adding 7·3^h for the marked co stays in signed range. The terminal multiplier test forms its low bits in unsigned arithmetic then reduces modulo its explicit mask, as in the previous certificate. The linked verifier continues to use BigInt. No 128-bit slope product is used in the comparisons.

## Replay

Extract the C++ block from the [pinned length-78 receipt](https://github.com/eliottcassidy2000/math/blob/1e591d766e099b20d6b6b403d1a0ffce51a67e9d/research/collatz-third-square-join-exclusion-76-suffix-height-quotient.md) as `scan78.cpp` and the Node block from the [pinned length-75 receipt](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) as `veto.cjs`. Keep its final assertion requiring no open tape. Apply this exact patch recipe:
```python
from pathlib import Path
s = Path("scan78.cpp").read_text()
s = s.replace("[79]", "[80]").replace("i<79;i++)P3", "i<80;i++)P3")
s = s.replace("while(A*P2[L]>=D*P3[floorH])", "while((A*P2[L])/D>=P3[floorH])")
s = s.replace("A*P2[L]>D*P3[h+L-l]", "(A*P2[L]-1)/D>=P3[h+L-l]")
s = s.replace("A*P2[l]<D*P3[h]", "(A*P2[l])/D<P3[h]")
s = s.replace("nheight++;\n  I H","nheight++;\n  if(h>=78) abort();\n  I H")
Path("scan79.cpp").write_text(s)
```
Then:
```sh
g++ -O3 -std=c++17 scan79.cpp -o scan79
./scan79 79 79 > tapes-79.tsv
sha256sum tapes-79.tsv
node veto.cjs tapes-79.tsv
```
