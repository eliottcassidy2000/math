# The twelve cheapest complete guard moduli fail below 2^64

Extending the [first seven moduli](https://github.com/eliottcassidy2000/math/blob/ce8476792abdc62ac343d4b73ae12052b2831989/research/ramanujan-gilbreath-seven-smallest-guard-moduli-no-uint64-start.md), the next five complete-guard moduli also have **no start below 2^64 at which all thirteen marks are prime**. The largest tested modulus is 19,464,596,127,606,630. This is an exclusion for specified complete guard progressions, not an unrestricted prime-start scan or a result at Gilbreath's wall.

| Rank | Replacements from 43# | Modulus | Outer / middle phases per template | Template/start pairs | After trial sieve |
|---:|---|---:|---:|---:|---:|
| 8 | {41,43} → {47,53} | 18485058693811710 | 3128 / 5967 | 18152351 | 2188 |
| 9 | {43} → {61} | 18559266075159810 | 2205 / 5867 | 16046117 | 1911 |
| 10 | {37} → {53} | 18740171637257070 | 2734 / 6418 | 18017460 | 2041 |
| 11 | {41} → {59} | 18826412648012970 | 3128 / 6008 | 17903510 | 2112 |
| 12 | {41} → {61} | 19464596127606630 | 3128 / 6008 | 17316554 | 2023 |

There were 87,435,992 new template/modulus/start triples. Of these 10,275 survived trial division on all sites; each survivor had a failing base-2 strong test at some marked site, a deterministic compositeness witness. All minimum residues exceeded 2048, so no prime equal to a trial divisor is dropped. Reflected shapes were tested separately. Across the first twelve moduli the cumulative count is 223,341,289 triples, not deduplicated across different moduli. The eighth modulus is the first double swap in product order. The next untested modulus is 19,835,154,277,048,110 (31→47).

## Replay

Use the [base enumerator](https://github.com/eliottcassidy2000/math/blob/aad1f4905eb038b2cbcb74768e75a9c592f73fa7/research/gilbreath-thirteen-site-minimum-guard-progressions-no-uint64-start.md) with the [parameter and prime-sieve adapter](https://github.com/eliottcassidy2000/math/blob/ce8476792abdc62ac343d4b73ae12052b2831989/research/ramanujan-gilbreath-seven-smallest-guard-moduli-no-uint64-start.md). The optional speed change is to compute cap=floor((2^64−1−a)/M)+1 once per phase and add cap to the tested count before looping. Inside that loop, form the BigInt candidate only for unmarked array positions. The cap exactly enforces the strict start cutoff, and the full sieve array can still use the universal ceil(2^64/M) length.

Continue the product-ordered queue one additional tuple past the five tested rows. Thirteen odd guards are mandatory; fourteen cost at least 47#, already above this whole segment. For thirteen guards the queue orders all strictly increasing tuples of prime indices by product, not only single swaps. In each tuple use the original two templates and both reflections.

Per-orientation replay values (outer, reflected outer, middle, reflected middle), with [tested, trial survivors, full survivors, minimum positive phase]:
```json
[
  {
    "k": 8,
    "removed": [
      41,
      43
    ],
    "added": [
      47,
      53
    ],
    "mod": "18485058693811710",
    "leaves": [
      3128,
      5967
    ],
    "stats": [
      [
        3121521,
        345,
        0,
        "4069526527673"
      ],
      [
        3121526,
        386,
        0,
        "918306502411"
      ],
      [
        5954634,
        723,
        0,
        "3305545536257"
      ],
      [
        5954670,
        734,
        0,
        "2707783248187"
      ]
    ]
  },
  {
    "k": 9,
    "removed": [
      43
    ],
    "added": [
      61
    ],
    "mod": "18559266075159810",
    "leaves": [
      2205,
      5867
    ],
    "stats": [
      [
        2191640,
        252,
        0,
        "16300108411193"
      ],
      [
        2191631,
        258,
        0,
        "184722123961"
      ],
      [
        5831416,
        712,
        0,
        "1628033219777"
      ],
      [
        5831430,
        689,
        0,
        "5056352978617"
      ]
    ]
  },
  {
    "k": 10,
    "removed": [
      37
    ],
    "added": [
      53
    ],
    "mod": "18740171637257070",
    "leaves": [
      2734,
      6418
    ],
    "stats": [
      [
        2691195,
        292,
        0,
        "631454560343"
      ],
      [
        2691192,
        309,
        0,
        "6783085982971"
      ],
      [
        6317576,
        753,
        0,
        "8171919348557"
      ],
      [
        6317497,
        687,
        0,
        "107519555447"
      ]
    ]
  },
  {
    "k": 11,
    "removed": [
      41
    ],
    "added": [
      59
    ],
    "mod": "18826412648012970",
    "leaves": [
      3128,
      6008
    ],
    "stats": [
      [
        3064896,
        382,
        0,
        "2941656544433"
      ],
      [
        3064919,
        369,
        0,
        "2577513281641"
      ],
      [
        5886858,
        708,
        0,
        "622388887007"
      ],
      [
        5886837,
        653,
        0,
        "328753712227"
      ]
    ]
  },
  {
    "k": 12,
    "removed": [
      41
    ],
    "added": [
      61
    ],
    "mod": "19464596127606630",
    "leaves": [
      3128,
      6008
    ],
    "stats": [
      [
        2964451,
        337,
        0,
        "3235617121343"
      ],
      [
        2964431,
        358,
        0,
        "7178610001861"
      ],
      [
        5693868,
        653,
        0,
        "1861510981217"
      ],
      [
        5693804,
        675,
        0,
        "6205774381747"
      ]
    ]
  }
]
```

The archive distinction between [exact guard modulus](https://github.com/eliottcassidy2000/math/blob/b3c10c3439286112f1ad627224f547d2869ead92/research/gilbreath-thirteen-site-minimum-crt-guard-modulus.md), [phase abundance](https://github.com/eliottcassidy2000/math/blob/08e7d959fb458deeaa6b12ab339cda214a7a5381/research/gilbreath-43-primorial-exact-guard-phase-census.md) and [unrestricted finite prime cutoff](https://github.com/eliottcassidy2000/math/blob/ac9f8e1678d04ed3ddfc1e272d206b3d05b83456/research/littlewood-gilbreath-four-exception-thirteen-through-fifty-trillion.md) is essential: the present exclusion concerns only the first two coordinates of that comparison.
