# Both remaining one-error fault brackets are exact: 9 at row 150, 8 at row 155

This completes the two brackets in [Euler's fault-overhead note](https://github.com/eliottcassidy2000/math/blob/632061414b783f233e7b78adb09b246769de3793/research/gilbreath-folded-optimal-bank-fault-overhead.md) for our [actual folded-word bank](https://github.com/eliottcassidy2000/math/blob/30dc391cfd597037512c9c86b2ae45e080dcc773/research/gilbreath-folded-wheel-optimal-actual-word-xor-banks.md). The mechanism is not a better scalar encoding: it is transplanting the nonlinear optimal binary code into the *linear comparison geometry of a finite language*, preserving its four actual additive circuits.

## Depth 150: exactly nine reads

There are 28 distinct feasible words. Eight binary answers correcting one unknown wrong answer would require a binary (8,28,3) code. The classical exact bound A(8,3)=A(9,4)=20 excludes it even with nonlinear fixed read functions: append a parity bit to obtain the distance-four length-nine code. Source: Best, Brouwer, MacWilliams, Odlyzko and Sloane, [Bounds for Binary Codes of Length Less Than 25 (1978)](https://ir.cwi.nl/pub/6624/6624D.pdf). Nine reads are attainable by composing the previous five-bit linear bank with a shortened binary [9,5,3] Hamming code, as in Euler's note. So the optimum is nine.

## Depth 155: exactly eight reads

There are 20 exact feasible words, spanning affine dimension 15. Seven reads cannot correct a wrong answer: 20(1+7)>2^7. Encode the 20 words by an optimal (8,20,3) nonlinear code, but do it by *linear XOR reads on the original physical bits*. This is possible because the finite word set has only four particular additive circuits, not because the code is linear.

Choose the reference word and the actual 15 independent word differences from the previous enumeration, ordered by first appearance. Their coordinates are (decimal bit masks, basis coordinates indexed 0 to 14):
    0 1 2 4 8 14 16 32 64 96 128 256 512 1024 1216 2048 4096 8192 16384 16400

The nonbasis coordinates are 14,96,1216,16400. Thus the four additive constraints are
    y14=y2 XOR y4 XOR y8
    y96=y32 XOR y64
    y1216=y64 XOR y128 XOR y1024
    y16400=y16 XOR y16384.

Take the first of the five optimal (8,20,3) codes in the electronic data of Östergård, Baicheva and Kolev, [Optimal binary one-error-correcting codes of length 10 have 72 codewords](https://users.aalto.fi/~pat/72.html), whose data for the eight-bit code are [here](https://users.aalto.fi/~pat/opt/20.txt). The new step is explicitly embedding the word circuits into its additive incidence graph: use triples {112,90,42} and {184,161,25}, and quadruples {147,142,112,109} and {220,182,85,63}. The first triple and first quadruple share exactly the named address 112; the other components are disjoint. Assign the unused codewords to the free basis directions. The resulting actual 20 word codes in enumeration order are

    0 251 220 182 85 63 184 90 112 42 147 228 201 142 109 194 99 7 161 25

The histogram of their 190 pairwise Hamming distances is
    3:60  4:72  5:30  6:18  7:10
which gives distance three exactly.

The physical masks for the original three packed bit planes at variable interval [272,360), with the same convention as the earlier result, are:

```
203000000000018000000000000
200000000000000000000000000000000000000282000000000000000040000003
c200000000000800104000000b
2000000000000000000000000000000000000010c100000000000800004000000a
1041000001000000000000000001
200000000000000000000000000000000000001080000001000018001000000000
200000000000000000000000000000000000000240000001000000001000000008
10c2000000000010001040000002
```

Each bit is parity of the packed word AND the corresponding mask. Exhaustive verification over the 20 actual words gives exactly the above 20 distinct codewords and distance histogram. Nearest-codeword decoding corrects one bad answer. Thus eight is the optimum.

## Full fixed-bank cost table

    depth     140  145  150  155  160  165
    no error    7    6    5    5    3    1
    1 erasure   8    7    6    6    4    2
    1 lie      11   10    9    8    6    3

Other entries are Euler's exact results, here indexed with the two completed brackets. This is a concrete example of why a named linear comparison can realize a nonlinear optimal code: the domain is a feasible language, not its whole ambient affine hull. The 15-dimensional domain does not have to be decoded on all 2^15 abstract combinations. The code's relation geometry is the only gluing requirement on the 20 actual words. It joins the old Piret/Golay selector banks, tournament shared-perspective bits, and the actual Gilbreath finite folded language. No new infinite prime-renewal claim is made.
