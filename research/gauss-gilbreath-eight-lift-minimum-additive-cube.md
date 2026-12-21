# The eight-lift bank fits in an additive cube of span 3,778

The eight observed nine-prime charts at unit scale and drift five are held fixed. Their placement is conditional. In the class of additive root cubes

    {iD+jE+kF : i,j,k in {0,1}},

the exact least disjoint locally admissible root span is **3,696**. The unique positive sorted edge triple at the minimum is **(420,798,2478)**. Thus the complete 72-term span, including the last chart, is **3,778**, down from [10,918 in the 4×2 grid](https://github.com/eliottcassidy2000/math/commit/1bee299d36b5428626061aefa6c120cebb5641e7) and [117,682 in the arithmetic progression](https://github.com/eliottcassidy2000/math/commit/3eb93a7170f5b818e7e311bf8a2c8967f99b1ca0). None of these lower bounds is asserted outside its own placement class.

Use the same chart IDs as the grid note. The sorted starts are

    0  420  798  1218  2478  2898  3276  3696.

Exactly eight orders pass the whole wheel:

| Order | Number of avoiding phases |
|:--|--:|
| 21345670 | 32,133,024,000 |
| 23145670 | 80,289,792,000 |
| 61345270 | 15,550,920,000 |
| 63145270 | 48,201,753,600 |
| 70426135 | 32,133,024,000 |
| 70426315 | 80,289,792,000 |
| 70526134 | 15,550,920,000 |
| 70526314 | 48,201,753,600 |

For order 23145670 one verified phase is 207718332879744427783897051 modulo 557940830126698960967415390, the primorial through 71. Its reflection gives the other maximal-phase order.

## Minimality

Translate and flip individual cube axes to make generators positive; permute axes to take D<E<F. The required starts are odd, so each edge is even. The six mandatory chart offsets exhaust all but one allowable start phase mod 3, so each edge is also divisible by 3. Distinct closed chart intervals of span 82 require pairwise gaps ≥84. For sorted positive edges the necessary and sufficient conditions are

    D≥84, E−D≥84, F−E≥84, |F−D−E|≥84.

The minimum difference of subset sums is among these four values: every difference is, up to sign, a signed sum with coefficients in {−1,0,1}; all other nonzero cases are bounded by one of these four. Enumerate T=D+E+F in multiples of six up through 3696, then D and E in multiples of six with the four displayed bounds. A mandatory set is the union of the six common offsets at the eight roots. Discard if a prime through 71 is exhausted. The candidates after this test are exactly:

| Root span | Edges | Admissible assignments |
|--:|:--|--:|
| 2268 | 420, 798, 1050 | 0 |
| 2520 | 630, 798, 1092 | 0 |
| 2856 | 168, 378, 2310 | 0 |
| 2940 | 420, 798, 1722 | 0 |
| 3066 | 420, 1218, 1428 | 0 |
| 3486 | 420, 1050, 2016 | 0 |
| 3486 | 420, 1386, 1680 | 0 |
| 3528 | 420, 630, 2478 | 0 |
| 3696 | 420, 798, 2478 | 8 |

For replay: of the triples up to the stopping span, 2,269 survive the mandatory tests at 5 and 7, and 33 survive 5 through 19. The nine table rows survive all mandatory tests. For each remaining grid, enumerate the 40,320 chart permutations, forming the 72 offsets and checking that no odd prime ≤71 has every residue occupied. Even offsets automatically protect 2; larger primes cannot be exhausted. One may prune partial orders as soon as a prime is exhausted. Direct residue evaluation of complete orders at the winner yields the eight rows above.

Distinct fresh guard primes beyond the full span can kill the 1,818 omitted even offsets, giving 72 consecutive primes under Dickson. This is not an observed cube of starts. The organizing point is to retain the [actual eight-chart fibre](https://github.com/eliottcassidy2000/math/commit/91c41a49cd78f0a88c7d28e0118ee195e97ed559), compress its placement through a tensor of three two-point axes, and apply the [mandatory-versus-selected wheel distinction](https://github.com/eliottcassidy2000/math/commit/912f9f4d2fc5b47346ba604f411d456afde7393e) only after that change of coordinates.
