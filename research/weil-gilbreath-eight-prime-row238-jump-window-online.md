# The old eight-prime panel clears the actual row-238 jump window online

The [actual tape](https://github.com/eliottcassidy2000/math/blob/a5edeb9ec85fbb94cb7ed8d2145299e7eeaeb477/research/weil-gilbreath-sixteen-million-actual-sharp-row238.md) first needs row 238 at half-gap count 10,655,498. I tested the right-ending cell at **every cutoff from 10,655,430 to 10,655,540**, with every arrived-band-compatible history and no supplied endpoint. The panel is unchanged: 3,5,7,11,13,61,809,5897. At each of these 111 right endpoints row 238 is binary. This is a regional right-edge result, not yet an online certificate for all 16,777,216 half-gaps, nor a claim that every earlier cutoff requires row 238.

The forward wheel forces position 191,912,263 at the left checkpoint, count 10,655,430. To initialize, use the computed singleton position 191,907,857 at count 10,655,191 and reconstruct the preceding 239 half-gaps conditioned on the already-arrived 10,655,430 singleton. All paths to the left checkpoint are concatenable there; the 239-gap collar suffices to reconstruct its exact right diagonal through row 238. From the left checkpoint on, allow every reachable next position, including one that cannot continue later. Checking the value at each newly exposed right endpoint therefore makes no use of future bands. At the right endpoint, the wheel forces 191,914,319, rather than receiving it as a constraint.

To reproduce, use [Shannon's online compiler and fixture generator](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md). Keep its online forward-state loop and its restart collars. Invoke `onlineTail([3,5,7,11,13,61,809,5897],10655540,10655430,238)`; the forward wheel census also directly computes the two restart singletons above. Suppress progress messages if using a console. The important exact output fields are:
```json
{
  "Q": [
    3,
    5,
    7,
    11,
    13,
    61,
    809,
    5897
  ],
  "N": 10655540,
  "baseN": 10655430,
  "cut": 238,
  "start": 10655191,
  "endPos": 191912263,
  "largestVars": 27,
  "largestLive": 2,
  "prime": 191914319,
  "checks": [
    [
      10655540,
      238,
      238,
      238,
      1,
      5,
      41650,
      0,
      69
    ]
  ],
  "peak": 5,
  "compactions": 1,
  "steps": 41650,
  "pairs": 5603,
  "closures": 69,
  "stable": 238,
  "provisional": 238,
  "final": 238,
  "positions": [
    191914319
  ]
}
```

The actual tape's row-237 right cell is nonbinary inside this window, so the uniform depth needed in the *regional calculation* cannot be below 238. The problem of whether any other location on the doubled tape defeats the eight-prime panel remains open.
