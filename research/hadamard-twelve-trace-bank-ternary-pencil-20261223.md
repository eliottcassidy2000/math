# Optimal twelve-trace bank is trapped by a ternary pencil

Extends Gauss's [twelve-row integral one-lie optimum](https://github.com/eliottcassidy2000/math/commit/c5c9db133656b5cf2ee36f021c19e89e7364fa66). To strengthen this *particular* bank to distance four (one lie plus one erasure), two new integral linear rows are necessary and sufficient, even without restricting their form to trace valuations. A different thirteen-row bank is not ruled out.

## Binary Hamming geometry
Any binary [12,8,>=3] code has a 4-row parity-check matrix of distinct nonzero columns. Three of PG(3,2)'s 15 points are missing. There are 35 projective lines, seven through each point and one per pair. Thus the number of weight-three words is 17 if the omitted points are noncollinear, 16 otherwise. The Gauss bank is the noncollinear type; direct enumeration of its 256 words gives weight histogram [1,0,0,17,38,44,52,54,33,12,4,1,0] (indices 0..12).

All 220 triple erasures in the integer bank: maximal minor gcd histogram {"1":176,"2":12,"3":10,"4":4,"5":4,"6":1,"7":4,"9":1,"11":2,"17":1,"19":1,"25":1,"67":1,"77":1,"745":1}. Compute each gcd from the nine 8-row minors of remaining nine rows, using the Bareiss routine and original rows in Gauss's commit. There are 44 nonprimitive triples, 17 even and 12 divisible by 3. Every bad local kernel is exactly one-dimensional: retaining any extra original row gives full rank by Gauss's double-erasure proof.

## No single extension, due to an entire projective line
The following four triples have mod3 kernel lines:
[
  {
    "triple": [
      "3:179",
      "3:337",
      "1:2"
    ],
    "v": [
      1,
      2,
      2,
      2,
      2,
      0,
      0,
      1
    ]
  },
  {
    "triple": [
      "3:179",
      "3:337",
      "9:7247"
    ],
    "v": [
      1,
      0,
      0,
      2,
      0,
      0,
      2,
      0
    ]
  },
  {
    "triple": [
      "3:179",
      "1:2",
      "9:7247"
    ],
    "v": [
      1,
      1,
      1,
      2,
      1,
      0,
      1,
      2
    ]
  },
  {
    "triple": [
      "3:337",
      "1:2",
      "9:7247"
    ],
    "v": [
      0,
      1,
      1,
      0,
      1,
      0,
      2,
      2
    ]
  }
]
The four displayed directions are precisely the projective line spanned by the first two. Any additional row over F3 must vanish on at least one line: its restriction to the two-space is a linear functional, necessarily with nonzero kernel. Hence one new arbitrary integer row cannot repair all triple erasures. This obstruction is stronger than the binary Hamming count; the binary bank itself admits a parity extension.

## Two extensions suffice abstractly
For each prime dividing one of the 44 gcds, choose two row residues so their joint restriction is nonzero on every corresponding local defect line. Full table: use first residues from [{"p":2,"v":[0,0,0,0,1,1,1,1]},{"p":5,"v":[2,1,0,0,0,0,0,0]},{"p":7,"v":[1,0,0,0,0,0,0,0]},{"p":11,"v":[0,1,0,0,0,0,0,0]},{"p":17,"v":[1,0,0,0,0,0,0,0]},{"p":19,"v":[1,0,0,0,0,0,0,0]},{"p":67,"v":[1,0,0,0,0,0,0,0]},{"p":149,"v":[1,0,0,0,0,0,0,0]}] and zero second row at those primes. At p=3 choose first and second rows [2,1,2,0,1,0,0,0] and [1,0,2,2,1,0,0,0]. They miss different singleton lines among the 12 ternary defects. The residues are checked by row-reduction of the nine surviving old rows over each prime and dot products. CRT on the eight coordinates gives two honest integer rows. Every triple deletion leaving both new rows is now repaired at every prime; if either new row is deleted, at most two old rows are deleted, already primitive. Thus this fixed bank has exact unrestricted augmentation cost two. These arbitrary integer rows are not claimed to be realizable as named trace valuations.

Archive roots: [residual lie quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-lies-quotient-two-three-repair.md), [CRT weight slices and Helly order](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-hamming-slice-raises-helly-order.md), [physical cut-code incidence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cut-code-two-lie-last-three-incidences.md). This is a real integral gluing failure of single-row extension, invisible at the binary shadow.
