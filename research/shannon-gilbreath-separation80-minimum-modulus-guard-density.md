# The separation-80 guard problem: minimal CRT volume, exact density, and first representatives

Extend [Erdős's sharp 12/13/14/12 guard counts](https://github.com/eliottcassidy2000/math/blob/d4d77e75e3d50f71a81cba64e61737934fa53d90/research/erdos-gilbreath-cubic-dead-separation80-exact-guard-budget.md) and [Hardy's exact separation wheel](https://github.com/eliottcassidy2000/math/blob/0875f40c8cec4523e10807aab53d56fd2088c6f2/research/hardy-gilbreath-cubic-dead-common-phase-through-nineteen.md). The twelve marked offsets are
    0,12,30,44,62,74,80,98,110,128,140,158.
Here the objective is the complete composite-guard certificate, not yet the twelve-prime realization.

## Minimum modulus

At fixed number k and mandatory largest-prime ceiling C, any guard prime set has product at least the product of the smallest k-1 available primes (starting at 13) and C, or the k smallest primes when C itself is the kth. The earlier witness attains exactly this bound in all four phases. Adding another prime cannot improve the product: the product of the smallest k+1 primes exceeds that bound in every case. Hence each minimizing prime set is unique, even among arbitrary-size guard sets. Multiply by 2310 to obtain the full modulus M.

## All minimum-volume panels, not merely one

For each fixed prime set, let H be the holes remaining after base phase sieving. For every guard p, its options are the distinct residue masks H∩(r mod p) that avoid all retained offsets. Order the primes by increasing number of options. Define
    F(j,T)=Σ_(option O at prime j) F(j+1,T\O),
    F(k,T)=[T=empty].
Because k is globally minimal, no admissible full panel can have a redundant guard. Thus options disjoint from the current T may be skipped and reaching T empty early gives zero. Memoizing j,T counts exactly every panel once, unlike branching on arbitrary uncovered holes; each residue assignment maps bijectively to a CRT root. For speed, reject if the union of remaining option masks misses T or their summed maximal coverage is smaller than |T|. Enumeration of the same recursion with CRT transport yields the least positive representative for each phase.

Exact results (conditional fraction means fraction among residues safe for all 12 marked offsets at the guard primes, NOT actual prime probability):
```json
[
  {
    "root": 629,
    "primes": [
      13,
      17,
      19,
      23,
      29,
      31,
      37,
      41,
      43,
      47,
      53,
      71
    ],
    "count": "12",
    "states": 661,
    "product": "2313830251880493175830",
    "safeDen": "1426983671393280",
    "density": 5.186205855095626e-21,
    "conditionalFraction": 8.409346400077182e-15
  },
  {
    "root": 1259,
    "primes": [
      13,
      17,
      19,
      23,
      29,
      31,
      37,
      41,
      43,
      47,
      53,
      59,
      61
    ],
    "count": "26",
    "states": 2244,
    "product": "117288381359406970983270",
    "safeDen": "55700735512181760",
    "density": 2.2167583607730214e-22,
    "conditionalFraction": 4.667801916962801e-16
  },
  {
    "root": 1469,
    "primes": [
      13,
      17,
      19,
      23,
      29,
      31,
      37,
      41,
      43,
      47,
      53,
      59,
      61,
      67
    ],
    "count": "24358",
    "states": 28307,
    "product": "7858321551080267055879090",
    "safeDen": "3063540453169996800",
    "density": 3.09964409596494e-21,
    "conditionalFraction": 7.950931405131463e-15
  },
  {
    "root": 2099,
    "primes": [
      13,
      17,
      19,
      23,
      29,
      31,
      37,
      41,
      43,
      47,
      53,
      59
    ],
    "count": "6",
    "states": 2012,
    "product": "1922760350154212639070",
    "safeDen": "1136749704330240",
    "density": 3.1205136924727915e-21,
    "conditionalFraction": 5.278206783027168e-15
  }
]
```

The lowest modulus belongs to phase 2099, but the largest **measure of the optimal-volume certificate family** belongs to phase 629: 5.1862e-21 versus 3.1205e-21. Conditioning on local safety for the retained offsets gives 8.4093e-15 versus 5.2782e-15. The phase 1469 has 24,358 panels but a much larger modulus; its conditional fraction 7.9509e-15 nearly catches phase629. Thus minimizing the local cost and maximizing the mass of the optimized family are different objectives.

The denominator for the conditional local fraction is ∏(p−ν_p) over its guard prime set, where ν_p counts distinct retained residues. Each complete assignment is a separate safe residue class. A prime-tuple asymptotic in each fixed CRT class would lead to the same relative fraction under the Hardy–Littlewood conjecture, but the actual twelve-prime event is not proved.

Minimum positive CRT representatives and their guard residue vectors (listed residue r instructs x≡−r mod p):
```json
[
  {
    "root": 629,
    "count": 12,
    "min": "25740252318060350699",
    "w": [
      [
        13,
        8
      ],
      [
        17,
        14
      ],
      [
        19,
        8
      ],
      [
        23,
        22
      ],
      [
        29,
        3
      ],
      [
        37,
        35
      ],
      [
        31,
        9
      ],
      [
        41,
        13
      ],
      [
        43,
        18
      ],
      [
        53,
        24
      ],
      [
        47,
        38
      ],
      [
        71,
        2
      ]
    ],
    "countAll": 12,
    "minAll": "25740252318060350699",
    "wAll": [
      [
        13,
        8
      ],
      [
        17,
        14
      ],
      [
        19,
        8
      ],
      [
        23,
        22
      ],
      [
        29,
        3
      ],
      [
        37,
        35
      ],
      [
        31,
        9
      ],
      [
        41,
        13
      ],
      [
        43,
        18
      ],
      [
        53,
        24
      ],
      [
        47,
        38
      ],
      [
        71,
        2
      ]
    ]
  },
  {
    "root": 1259,
    "count": 26,
    "min": "7158970656194017014689",
    "w": [
      [
        13,
        3
      ],
      [
        17,
        14
      ],
      [
        19,
        8
      ],
      [
        23,
        14
      ],
      [
        29,
        3
      ],
      [
        31,
        24
      ],
      [
        37,
        33
      ],
      [
        41,
        20
      ],
      [
        43,
        18
      ],
      [
        47,
        38
      ],
      [
        53,
        2
      ],
      [
        61,
        54
      ],
      [
        59,
        55
      ]
    ],
    "countAll": 26,
    "minAll": "7158970656194017014689",
    "wAll": [
      [
        13,
        3
      ],
      [
        17,
        14
      ],
      [
        19,
        8
      ],
      [
        23,
        14
      ],
      [
        29,
        3
      ],
      [
        31,
        24
      ],
      [
        37,
        33
      ],
      [
        41,
        20
      ],
      [
        43,
        18
      ],
      [
        47,
        38
      ],
      [
        53,
        2
      ],
      [
        61,
        54
      ],
      [
        59,
        55
      ]
    ]
  },
  {
    "root": 1469,
    "count": 24358,
    "min": "26759524353877906289",
    "w": [
      [
        13,
        3
      ],
      [
        17,
        14
      ],
      [
        19,
        8
      ],
      [
        23,
        1
      ],
      [
        29,
        3
      ],
      [
        31,
        9
      ],
      [
        37,
        3
      ],
      [
        41,
        9
      ],
      [
        43,
        15
      ],
      [
        47,
        25
      ],
      [
        53,
        2
      ],
      [
        59,
        20
      ],
      [
        61,
        54
      ],
      [
        67,
        18
      ]
    ],
    "countAll": 24358,
    "minAll": "26759524353877906289",
    "wAll": [
      [
        13,
        3
      ],
      [
        17,
        14
      ],
      [
        19,
        8
      ],
      [
        23,
        1
      ],
      [
        29,
        3
      ],
      [
        31,
        9
      ],
      [
        37,
        3
      ],
      [
        41,
        9
      ],
      [
        43,
        15
      ],
      [
        47,
        25
      ],
      [
        53,
        2
      ],
      [
        59,
        20
      ],
      [
        61,
        54
      ],
      [
        67,
        18
      ]
    ]
  },
  {
    "root": 2099,
    "count": 6,
    "min": "506094367323125285879",
    "w": [
      [
        13,
        8
      ],
      [
        17,
        16
      ],
      [
        19,
        18
      ],
      [
        23,
        3
      ],
      [
        31,
        11
      ],
      [
        29,
        25
      ],
      [
        37,
        11
      ],
      [
        43,
        28
      ],
      [
        47,
        14
      ],
      [
        41,
        20
      ],
      [
        53,
        38
      ],
      [
        59,
        32
      ]
    ],
    "countAll": 6,
    "minAll": "506094367323125285879",
    "wAll": [
      [
        13,
        8
      ],
      [
        17,
        16
      ],
      [
        19,
        18
      ],
      [
        23,
        3
      ],
      [
        31,
        11
      ],
      [
        29,
        25
      ],
      [
        37,
        11
      ],
      [
        43,
        28
      ],
      [
        47,
        14
      ],
      [
        41,
        20
      ],
      [
        53,
        38
      ],
      [
        59,
        32
      ]
    ]
  }
]
```
These are CRT representatives, not proven prime starts. The minimum-product phase need not have the smallest representative: root629 wins that objective too among the four minimizing sets.

**No extra bridge guards are needed.** In all four base phases, omitted offset 76 is already divisible by 3 and 5 and offset 78 by 7. The intervening even integer positions are composite. Consequently every listed panel would produce **twelve consecutive primes in one block**, not merely two disjoint windows, if the twelve retained offsets were prime. Dickson supplies conditional infinitude because the CRT guards avoid the retained sites.

Cross-links: the [mixed prime quarter-cost trade](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md) also distinguishes the price of an integral guard from a selected phase; the [sparse common-wheel phase cover](https://github.com/eliottcassidy2000/math/blob/52feda3e983bfe3385bd04c879a708b1d6600271/research/shannon-gilbreath-all-width-signed-unit-seam-phase-cover.md) counts distinct registers without assuming prime realizability; [the overlapped Smith carry](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-gilbreath-overlap-forest-arithmetic-tensor-smith.md) preserves individual local overlap weights rather than only total support. The guard-volume problem is an exact finite arithmetic model, not a proof of Gilbreath.
