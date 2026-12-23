# 000045 — Exact puncture rank law in every Type II tournament kernel fiber

Source encounter: [pinned 000045](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000045-pke-from-white-box-key-hiding), README opening scope only. Independent punctured code geometry and tournament deletion, no key extraction or cryptographic analysis.

For any Type II code C of length n=8k, r=n/2, take a uniformly chosen tournament A in its row-even rank-r fiber of [000042](https://github.com/eliottcassidy2000/math/commit/0663ecbb91c2fc4e38ddebc76d7efe7d1914cd44). Put q'(x)=binom(wt(x),2)+wt(x) mod2, vanishing at weights 0 or3 mod4. Let S be a named deletion set, E=coordinate space supported on S, C_S=C∩E and c=dim C_S. Define E0=E∩C_S^perp (standard dot orthogonality). Then for L=im A,
rank(A with S rows and columns deleted) = r−c−dim(L∩E0).

**Exact distribution.** Define N_j to be the number of j-dimensional q'-singular subspaces U≤E0 with U∩C_S=0. If K_l is the number of named fiber matrices with dim(L∩E0)=l, then
sum_{l≥j} [l choose j]_2 K_l = N_j 2^(binom(r−j,2)).
Descending Gaussian inversion yields every K_l exactly. In particular N_j is 2^(cj) times the singular-subspace count in E0/C_S, with its induced quadratic form. No specific coordinate code choices remain except this named restriction.

## Proof
Every fiber matrix is idempotent and an ordinary projection onto L along C. Its image L is q'-singular because q(y)=yᵗAy=yᵗy for y∈L. Conversely any q'-singular complement L to C yields a tournament projection: for x=c+y with c∈C, y∈L, xᵗAx=c·y+wt(y) mod2=q(x), using q(c)=0 and even weight c. Choose a reference complement L0. All possible L are graphs of f:L0→C; the q' condition is precisely that the B-pairing of f with L0 is alternating, since C and L0 are perfectly paired by B=I+J and both q'-singular. If U is q'-singular, disjoint from C and of dimension j, requiring U≤L pins f on its j-dimensional projection to L0. Compatibility on those prescribed rows/columns follows from q' singularity; arbitrary alternating entries remain on the complement. Exactly 2^binom(r−j,2) such f exist.

Let T be the coordinate space on the retained vertices. Since A is projection along C, A(T)=L∩(T+C)=L∩C_S^perp, with dimension r−c (equivalently use dim(C∩T)=r−|S|+c). Project to the retained coordinates to get the principal submatrix; the lost image is exactly L∩E0. That proves rank. Count j-subspaces of each L∩E0 two ways to obtain the Gaussian moments. Finally C_S is a q'-singular radical subspace of E0 under B because its words are even and dot-orthogonal to E0. A j-subspace of the quotient has exactly 2^(cj) disjoint linear lifts, all q'-singular.

## Exact Golay examples
Golay distance8 gives c=0 for |S|<8 and for nonoctad 8-sets. On an octad c=1. Counts of singular subspaces in the relevant raw puncture space and resulting rank probabilities:
```
[
  {
    "s": 0,
    "oct": false,
    "N": [
      "1"
    ],
    "out": [
      "73786976294838206464"
    ],
    "rank": [
      [
        12,
        1
      ]
    ]
  },
  {
    "s": 1,
    "oct": false,
    "N": [
      "1"
    ],
    "out": [
      "73786976294838206464"
    ],
    "rank": [
      [
        12,
        1
      ]
    ]
  },
  {
    "s": 2,
    "oct": false,
    "N": [
      "1"
    ],
    "out": [
      "73786976294838206464"
    ],
    "rank": [
      [
        12,
        1
      ]
    ]
  },
  {
    "s": 3,
    "oct": false,
    "N": [
      "1",
      "1"
    ],
    "out": [
      "73750947497819242496",
      "36028797018963968"
    ],
    "rank": [
      [
        12,
        0.99951171875
      ],
      [
        11,
        0.00048828125
      ]
    ]
  },
  {
    "s": 4,
    "oct": false,
    "N": [
      "1",
      "5"
    ],
    "out": [
      "73606832309743386624",
      "180143985094819840"
    ],
    "rank": [
      [
        12,
        0.99755859375
      ],
      [
        11,
        0.00244140625
      ]
    ]
  },
  {
    "s": 5,
    "oct": false,
    "N": [
      "1",
      "15",
      "15"
    ],
    "out": [
      "73247599870716411904",
      "538848658540462080",
      "527765581332480"
    ],
    "rank": [
      [
        12,
        0.9926900863647461
      ],
      [
        11,
        0.007302761077880859
      ],
      [
        10,
        0.000007152557373046875
      ]
    ]
  },
  {
    "s": 6,
    "oct": false,
    "N": [
      "1",
      "35",
      "105",
      "30"
    ],
    "out": [
      "72533340624638705664",
      "1249953680635985920",
      "3679927979212800",
      "2061584302080"
    ],
    "rank": [
      [
        12,
        0.9830100685358047
      ],
      [
        11,
        0.016940031200647354
      ],
      [
        10,
        0.000049872323870658875
      ],
      [
        9,
        2.7939677238464355e-8
      ]
    ]
  },
  {
    "s": 7,
    "oct": false,
    "N": [
      "1",
      "71",
      "455",
      "345",
      "30"
    ],
    "out": [
      "71260760334732886016",
      "2510348869150179328",
      "15843495478558720",
      "23587423518720",
      "8053063680"
    ],
    "rank": [
      [
        12,
        0.9657633895985782
      ],
      [
        11,
        0.03402157122036442
      ],
      [
        10,
        0.0002147194027202204
      ],
      [
        9,
        3.196691977791488e-7
      ],
      [
        8,
        1.0913936421275139e-10
      ]
    ]
  },
  {
    "s": 8,
    "oct": false,
    "N": [
      "1",
      "135",
      "1575",
      "2025",
      "270"
    ],
    "out": [
      "69032810852399448064",
      "4699580939297095680",
      "54446360887296000",
      "138069776793600",
      "72477573120"
    ],
    "rank": [
      [
        12,
        0.9355690437369049
      ],
      [
        11,
        0.06369119830196723
      ],
      [
        10,
        0.0007378857844742015
      ],
      [
        9,
        0.0000018711943994276226
      ],
      [
        8,
        9.822542779147625e-10
      ]
    ]
  },
  {
    "s": 8,
    "oct": true,
    "N": [
      "1",
      "70",
      "420",
      "240"
    ],
    "out": [
      "71294383434670014464",
      "2477914379937382400",
      "14661987556392960",
      "16492674416640"
    ],
    "rank": [
      [
        11,
        0.9662190675735474
      ],
      [
        10,
        0.03358200192451477
      ],
      [
        9,
        0.0001987069845199585
      ],
      [
        8,
        2.2351741790771484e-7
      ]
    ]
  }
]
```
In particular a single or double deletion NEVER drops rank. A specified triple deletion drops rank exactly with probability 2^-11, iff its indicator lies in L. The expected number of such named triples is C(24,3)/2048=253/256, echoing the 23:11 Paley automorphism order in a genuinely different register. A fixed triple in L must be cyclic: its internal parity is one at each of its three vertices, hence each row has exactly one outgoing internal arc. Any two distinct such triples share exactly one site, because B vanishes on L and their weights are both odd. This is an exact 3-uniform linear intersecting family on the deletion deck.
For an octad, rank is always <=11, and rank11 occurs with probability approximately 0.9662190676. By comparison a nonoctad 8-set retains rank12 with probability approximately 0.9355690437. These are uniform-over-named-fiber probabilities, not uniform isomorphism-class probabilities.
Independently built all 64 labeled adjacency matrices with a fixed E8 Type II kernel by solving the tournament arc constraints and Gaussian-eliminating each principal submatrix on all 256 deletion subsets; all 16,384 direct cases match moments/inversion through every size, including C_S nonzero.

### Historical comparisons and peer inspiration
* [November path-weighted deletion tower](https://github.com/eliottcassidy2000/math/commit/ce33106a232cae0b3ea49f52663dfd646b8eb43e): rank deletion is another named deck read, whose exact distribution need not determine isomorphism.
* [March relative complex deletion gap](https://github.com/eliottcassidy2000/math/commit/f22f76c31092bfbf790d177a1c96917ef4ba75c6): the lost dimension is a literal supported image space, rather than merely a difference of ranks.
* [October Golay weight and Paley code construction](https://github.com/eliottcassidy2000/math/commit/1ff126f6ed0a21cebb3efaec0ffe1f13325b8907): the octad is precisely the first named deletion supporting a right-kernel word, but the rank defect also depends on its left/image register.
The peer's latest binary square-matrix product common-zero/defect threshold suggests testing not just rank but the named rank-loss space; this theorem makes that register and its distribution exact. No general open Erdős problem solved.
