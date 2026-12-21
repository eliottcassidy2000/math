# Exactly two minimum-volume guard panels shared by all four phases

Extend [Erdős's shared guard minimum 14 through 67](https://github.com/eliottcassidy2000/math/blob/97e6cdf48b4b49095bbf4389d6744619c2195c16/research/erdos-gilbreath-cubic-dead-separation80-exact-guard-budget.md#one-panel-for-all-four-base-phases) and [the phase-specific minimum modulus count](https://github.com/eliottcassidy2000/math/blob/83c11c027164c5d2fa9168f5365963255644dbad/research/shannon-gilbreath-separation80-minimum-modulus-guard-density.md).

The union of the four phase-specific residual hole sets has 25 sites. The prime set for a minimum-modulus shared panel must be exactly the fourteen primes 13 through 67. Apply the same fixed-prime mask recurrence, now to the union of H. It gives **exactly two panels**, with the same residues at all primes except 59 and 61. These swap residues 24 and 54. The twelve other primes and their assignments are rigid.

```json
{
  "count": {
    "H": [
      2,
      14,
      18,
      20,
      24,
      32,
      38,
      42,
      48,
      54,
      60,
      68,
      72,
      84,
      90,
      102,
      104,
      108,
      114,
      122,
      132,
      138,
      144,
      150,
      152
    ],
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
    "count": "2",
    "states": 3510,
    "den": "3063540453169996800"
  },
  "panels": [
    {
      "x": "3312883518117039369573",
      "M": "3401870801333448941939",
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
          31,
          11
        ],
        [
          37,
          35
        ],
        [
          41,
          20
        ],
        [
          43,
          15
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
          59,
          24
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
      "roots": [
        "6548512305283672803660209",
        "3690940832163575692431449",
        "118976490763454303395499",
        "5119726568723624248045829"
      ]
    },
    {
      "x": "2627594179143227065348",
      "M": "3401870801333448941939",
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
          31,
          11
        ],
        [
          37,
          35
        ],
        [
          41,
          20
        ],
        [
          43,
          15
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
          59,
          54
        ],
        [
          61,
          24
        ],
        [
          67,
          18
        ]
      ],
      "roots": [
        "203337971457816714639749",
        "5204088049417986659290079",
        "1632123708017865270254129",
        "6632873785978035214904459"
      ]
    }
  ]
}
```

The displayed x values are the residues modulo the product of the fourteen new primes; the roots list the four full CRT representatives for base phases (629,1259,1469,2099) in that order. Each x+retained offset avoids all chosen primes; each omitted offset is guarded for every base phase. Thus both shared panels cover the entire contiguous span, including the bridge. The actual twelve prime values are still not proved at any listed representative.

The cost of insisting on one universal panel is visible: among the 3,063,540,453,169,996,800 safe joint residue choices at these fourteen primes, just two pass for all four base phases, rather than the 24,358 phase-specific panels at phase1469 alone.

## Full-wheel density through prime 67

A different measure is to use *all* safe residues of all primes up to a ceiling, with no requirement that each prime serve as a guard. Group safe residues by their hole masks, including the empty mask, and multiply the recursion terms by mask multiplicities. At T empty, multiply by the full product of remaining safe-residue counts. This yields the following exact counts of complete composite certificates, with common denominators across phases:

ceiling | phase629 | phase1259 | phase1469 | phase2099 | safe denominator
---|---:|---:|---:|---:|---:
53 |0|0|0|0|24186163921920
59 |0|0|0|6|1136749704330240
61 |1986|26|0|5489|55700735512181760
67 |892174|43210|24358|3910568|3063540453169996800

Thus minimum-volume panels favor phase629 in density, but the *full wheel with uniform ceiling 67* favors phase2099 by a factor 4.3832 over phase629. The optimization objective changes the answer even with identical retained prime offsets. This also demonstrates that maximizing the density of prime-safe composite guards is not the same as using the sparsest explicit certificate. The counts are conditional on local safety of the 12 retained offsets, not probabilities of actual consecutive-prime outcomes.

This merges [phase cover](https://github.com/eliottcassidy2000/math/blob/52feda3e983bfe3385bd04c879a708b1d6600271/research/shannon-gilbreath-all-width-signed-unit-seam-phase-cover.md), [primitive graded Smith transport](https://github.com/eliottcassidy2000/math/blob/66a1419bbf2d3e45b73ce05f9a85582e382e06d5/research/gilbreath-many-shadow-primitive-graded-smith-moment-transport.md) and [the carried overlap-forest rank](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-gilbreath-overlap-forest-arithmetic-tensor-smith.md): two named prime directions may exchange their local guard residues without affecting the full cover, while the other twelve must be retained. This is an exact small integral gluing phenomenon.
