# A prime-anchored actual Petersen square dependency sharing one factor with a cube trade

2026-12-23. Complements [Riemann's unconditional Petersen existence theorem](https://github.com/eliottcassidy2000/math/commit/2c05223ee669ffcdf04a1f039560e79ee1fdd89a) (the cited paper is the related cubic carrier template; Riemann's later proof supplies nonbipartite Petersen) and the [certified prime-anchor skew cube](https://github.com/eliottcassidy2000/math/commit/1a6455f44aadb6d1858b3dbc8c6878a76e3f157f). Here we exhibit the actual 15 factors and their certificates, at exactly the SAME certified prime anchor as the earlier cube. This is not a counterexample to Andrica.

## Physical named graph

Use outer pentagon vertices i mod5, inner pentagram vertices i mod5, with spoke i. Assign edge offsets
```
outer cycle i -> i+1 : -7644, -34992, 26436, -10932, 13452
spoke i              : -5808, 42636, 8556, -15504, -2520
inner step i -> i+2  : -31704, -22008, 23148, 37512, -20628
```
All 15 offsets distinct. With a_i the outer offsets, b_i=−a_(i−1)−a_i and c_i=a_i+a_(i+1)−a_(i+3). These two equations are exactly the zero-sum conditions at all ten vertices. Center q=10000000000000010501; each of the 15 edge labels q+offset is actually prime, with complete recursive Lucas certificates below. The ten vertex products are the products of their three incident primes, hence squarefree triprimes. They are all distinct, and their total product is the square of the product of the 15 named prime labels.

Prime anchor p=1000000000000003150299999999952126967534422874450683593751 has the same partial Pocklington factor 3^12*5^29*7³=33953089825809001922607421875 > sqrt(p) from the cube proof. Smallest Petersen mark minus p=35677666015577121831278697430, largest minus p=49815562975577125870475858902. Exact square check (largest−p−1)^2<4p. All prime factors exceed p^(1/4)sqrt(log p) (verify factor^4>p*140² because log p<140). The ten marks fit inside the exact Andrica-width interval (p,(sqrt(p)+1)^2).

**No balanced factor trade:** in any subset with square product, every factor used at a vertex must occur at its adjacent vertex as well, since each edge label appears precisely twice. Connected Petersen forces the entire subset or none. In any signed product equality the signs at adjacent vertices would have to oppose, impossible on Petersen's odd pentagon. Thus the ten marks give a genuine minimal square relation, not a balanced multiplicative trade. This is the precise nonbipartite regime of the cubic graph threshold.

## A shared single-prime overlap with the earlier cube

The 12 distinct cube labels and 15 Petersen labels intersect in exactly ONE prime 10000000000000033649, and their 8 and 10 physical triprime products are all distinct (an identical product would share all three factors). They all lie in the very same prime-start interval. In the combined unsigned prime-factor incidence matrix over F2 the kernel is exactly dimension2: remove the shared-label edge in each of the dual graphs. Both residual graphs stay connected, so every square relation's indicator is constant on each entire carrier. The shared-label equation imposes no further condition because each carrier contributes zero or two copies. Thus there are precisely two minimal independent square relations of sizes8 and10, with one physical prime overlap. Over the integers, the kernel of signed exponent relations has rank1: the cube's bipartition gives a primitive signed relation, whereas Petersen minus the shared edge remains connected and nonbipartite (one of its disjoint odd cycles survives), forcing all its signed coefficients zero. The cube minus its shared edge is connected bipartite, and the resulting opposite signs at its shared edge sum to zero automatically. These facts prove the *combined* integral-versus-binary defect exactly in a single physical frame, no local comparison chart relabeling.

## Full certificate data

All primes are proved with recursive Lucas certificates, not probable-prime tests used during discovery. For each entry n≥10000, verify complete factor multiset f of n−1, recursive primality of every factor (below10000 use trial division), a^(n−1)=1 mod n, gcd(a^((n−1)/s)−1,n)=1 for each distinct s|n−1. For anchor separately use F factor and witnesses from previous proof. Checked the 15 distinct labels, 10 distinct vertex products, square product, roughness, interval inequality, and the one-factor overlap exactly. Search used the explicit zero-sum formula and a random exploration of valid outer-cycle edges among 1052 certified/probable prime-offset candidates; final certificates use only exact modular identities. 
```json
{
  "q": "10000000000000010501",
  "a": [
    -7644,
    -34992,
    26436,
    -10932,
    13452
  ],
  "b": [
    -5808,
    42636,
    8556,
    -15504,
    -2520
  ],
  "c": [
    -31704,
    -22008,
    23148,
    37512,
    -20628
  ],
  "outer": [
    "1000000000000003150300000000001942530510000000321159452653",
    "1000000000000003150299999999987804633549999996281962291181",
    "1000000000000003150299999999993325593549999982760579155181",
    "1000000000000003150299999999998014406350000000079646994541",
    "1000000000000003150300000000001774053389999999917606207117"
  ],
  "inner": [
    "1000000000000003150299999999991077996909999995222433834173",
    "1000000000000003150299999999989669655310000006192128417293",
    "1000000000000003150299999999995237236749999986403597601421",
    "1000000000000003150299999999992648748910000002764085411773",
    "1000000000000003150299999999998469656589999997280367121037"
  ],
  "anchor": {
    "p": "1000000000000003150299999999952126967534422874450683593751",
    "F": "33953089825809001922607421875",
    "fac": [
      0,
      12,
      29,
      3
    ],
    "witnesses": {
      "3": "3",
      "5": "2",
      "7": "2"
    },
    "loGap": "14767492255577056059266401846",
    "hiGap": "47101626655577125383432657526",
    "root": "31622776601683843130605499585",
    "count": 31,
    "smoothCount": 15661
  },
  "primes": [
    "10000000000000002857",
    "9999999999999975509",
    "10000000000000036937",
    "9999999999999999569",
    "10000000000000023953",
    "10000000000000004693",
    "10000000000000053137",
    "10000000000000019057",
    "9999999999999994997",
    "10000000000000007981",
    "9999999999999978797",
    "9999999999999988493",
    "10000000000000033649",
    "10000000000000048013",
    "9999999999999989873"
  ],
  "cert": {
    "10709": {
      "a": "2",
      "f": [
        "2",
        "2",
        "2677"
      ]
    },
    "16981": {
      "a": "2",
      "f": [
        "2",
        "2",
        "3",
        "5",
        "283"
      ]
    },
    "17191": {
      "a": "3",
      "f": [
        "2",
        "3",
        "3",
        "5",
        "191"
      ]
    },
    "18713": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2339"
      ]
    },
    "19913": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "19",
        "131"
      ]
    },
    "21419": {
      "a": "2",
      "f": [
        "2",
        "10709"
      ]
    },
    "26863": {
      "a": "5",
      "f": [
        "2",
        "3",
        "11",
        "11",
        "37"
      ]
    },
    "34471": {
      "a": "6",
      "f": [
        "2",
        "3",
        "3",
        "5",
        "383"
      ]
    },
    "39791": {
      "a": "11",
      "f": [
        "2",
        "5",
        "23",
        "173"
      ]
    },
    "42839": {
      "a": "11",
      "f": [
        "2",
        "21419"
      ]
    },
    "50497": {
      "a": "5",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "2",
        "2",
        "3",
        "263"
      ]
    },
    "53917": {
      "a": "2",
      "f": [
        "2",
        "2",
        "3",
        "4493"
      ]
    },
    "57727": {
      "a": "3",
      "f": [
        "2",
        "3",
        "3",
        "3",
        "1069"
      ]
    },
    "113731": {
      "a": "3",
      "f": [
        "2",
        "3",
        "5",
        "17",
        "223"
      ]
    },
    "121867": {
      "a": "3",
      "f": [
        "2",
        "3",
        "19",
        "1069"
      ]
    },
    "197779": {
      "a": "3",
      "f": [
        "2",
        "3",
        "7",
        "17",
        "277"
      ]
    },
    "301177": {
      "a": "5",
      "f": [
        "2",
        "2",
        "2",
        "3",
        "3",
        "47",
        "89"
      ]
    },
    "517739": {
      "a": "2",
      "f": [
        "2",
        "13",
        "19913"
      ]
    },
    "895633": {
      "a": "5",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "3",
        "47",
        "397"
      ]
    },
    "1128247": {
      "a": "6",
      "f": [
        "2",
        "3",
        "7",
        "26863"
      ]
    },
    "1509941": {
      "a": "2",
      "f": [
        "2",
        "2",
        "5",
        "17",
        "4441"
      ]
    },
    "1760159": {
      "a": "7",
      "f": [
        "2",
        "227",
        "3877"
      ]
    },
    "1807063": {
      "a": "3",
      "f": [
        "2",
        "3",
        "301177"
      ]
    },
    "1854739": {
      "a": "2",
      "f": [
        "2",
        "3",
        "3",
        "3",
        "3",
        "107",
        "107"
      ]
    },
    "3019883": {
      "a": "2",
      "f": [
        "2",
        "1509941"
      ]
    },
    "3337837": {
      "a": "2",
      "f": [
        "2",
        "2",
        "3",
        "349",
        "797"
      ]
    },
    "4348691": {
      "a": "2",
      "f": [
        "2",
        "5",
        "61",
        "7129"
      ]
    },
    "6225829": {
      "a": "6",
      "f": [
        "2",
        "2",
        "3",
        "7",
        "137",
        "541"
      ]
    },
    "9767293": {
      "a": "2",
      "f": [
        "2",
        "2",
        "3",
        "19",
        "42839"
      ]
    },
    "13753433": {
      "a": "5",
      "f": [
        "2",
        "2",
        "2",
        "7",
        "11",
        "83",
        "269"
      ]
    },
    "20380627": {
      "a": "5",
      "f": [
        "2",
        "3",
        "3",
        "3",
        "7",
        "53917"
      ]
    },
    "27330491": {
      "a": "2",
      "f": [
        "2",
        "5",
        "11",
        "367",
        "677"
      ]
    },
    "27785677": {
      "a": "2",
      "f": [
        "2",
        "2",
        "3",
        "19",
        "121867"
      ]
    },
    "30345773": {
      "a": "2",
      "f": [
        "2",
        "2",
        "37",
        "379",
        "541"
      ]
    },
    "34169939": {
      "a": "2",
      "f": [
        "2",
        "11",
        "83",
        "18713"
      ]
    },
    "56325089": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "2",
        "1760159"
      ]
    },
    "367517167": {
      "a": "3",
      "f": [
        "2",
        "3",
        "1213",
        "50497"
      ]
    },
    "398624557": {
      "a": "5",
      "f": [
        "2",
        "2",
        "3",
        "11",
        "3019883"
      ]
    },
    "1186282147": {
      "a": "3",
      "f": [
        "2",
        "3",
        "7",
        "31",
        "53",
        "17191"
      ]
    },
    "1256996233": {
      "a": "5",
      "f": [
        "2",
        "2",
        "2",
        "3",
        "3",
        "3",
        "3",
        "3",
        "241",
        "2683"
      ]
    },
    "1567891363": {
      "a": "2",
      "f": [
        "2",
        "3",
        "19",
        "13753433"
      ]
    },
    "3041554807": {
      "a": "7",
      "f": [
        "2",
        "3",
        "3",
        "3",
        "56325089"
      ]
    },
    "804893754024469": {
      "a": "6",
      "f": [
        "2",
        "2",
        "3",
        "3",
        "3",
        "3",
        "17",
        "193",
        "419",
        "1807063"
      ]
    },
    "10000000000000002857": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "1553",
        "804893754024469"
      ]
    },
    "122665509751": {
      "a": "11",
      "f": [
        "2",
        "3",
        "5",
        "5",
        "5",
        "7",
        "7",
        "3337837"
      ]
    },
    "9999999999999975509": {
      "a": "2",
      "f": [
        "2",
        "2",
        "20380627",
        "122665509751"
      ]
    },
    "13736263736263787": {
      "a": "2",
      "f": [
        "2",
        "1303",
        "1733",
        "3041554807"
      ]
    },
    "10000000000000036937": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "7",
        "13",
        "13736263736263787"
      ]
    },
    "9999999999999999569": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "113731",
        "197779",
        "27785677"
      ]
    },
    "8622235711231": {
      "a": "3",
      "f": [
        "2",
        "3",
        "5",
        "491",
        "16981",
        "34471"
      ]
    },
    "10000000000000023953": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "173",
        "419",
        "8622235711231"
      ]
    },
    "10000000000000004693": {
      "a": "2",
      "f": [
        "2",
        "2",
        "2677",
        "27330491",
        "34169939"
      ]
    },
    "30871442029": {
      "a": "6",
      "f": [
        "2",
        "2",
        "3",
        "7",
        "367517167"
      ]
    },
    "123485768117": {
      "a": "2",
      "f": [
        "2",
        "2",
        "30871442029"
      ]
    },
    "2963658434809": {
      "a": "13",
      "f": [
        "2",
        "2",
        "2",
        "3",
        "123485768117"
      ]
    },
    "213383407306249": {
      "a": "17",
      "f": [
        "2",
        "2",
        "2",
        "3",
        "3",
        "2963658434809"
      ]
    },
    "10000000000000053137": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "29",
        "101",
        "213383407306249"
      ]
    },
    "10000000000000019057": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "398624557",
        "1567891363"
      ]
    },
    "7489436083": {
      "a": "3",
      "f": [
        "2",
        "3",
        "673",
        "1854739"
      ]
    },
    "9999999999999994997": {
      "a": "2",
      "f": [
        "2",
        "2",
        "11",
        "30345773",
        "7489436083"
      ]
    },
    "17361713948401": {
      "a": "34",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "3",
        "3",
        "5",
        "5",
        "1109",
        "4348691"
      ]
    },
    "10000000000000007981": {
      "a": "2",
      "f": [
        "2",
        "2",
        "5",
        "31",
        "929",
        "17361713948401"
      ]
    },
    "96340297979": {
      "a": "6",
      "f": [
        "2",
        "43",
        "47",
        "599",
        "39791"
      ]
    },
    "9999999999999978797": {
      "a": "2",
      "f": [
        "2",
        "2",
        "23",
        "1128247",
        "96340297979"
      ]
    },
    "9999999999999988493": {
      "a": "2",
      "f": [
        "2",
        "2",
        "131",
        "263",
        "57727",
        "1256996233"
      ]
    },
    "695216907675197": {
      "a": "2",
      "f": [
        "2",
        "2",
        "17",
        "4049",
        "4877",
        "517739"
      ]
    },
    "10000000000000033649": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "29",
        "31",
        "695216907675197"
      ]
    },
    "10000000000000048013": {
      "a": "2",
      "f": [
        "2",
        "2",
        "13",
        "181",
        "895633",
        "1186282147"
      ]
    },
    "624999999999999367": {
      "a": "3",
      "f": [
        "2",
        "3",
        "3",
        "571",
        "6225829",
        "9767293"
      ]
    },
    "9999999999999989873": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "624999999999999367"
      ]
    }
  }
}
```

Roots:
- [Petersen circulation](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-five-petersen-circulation.md): named cyclic edge geometry.
- [Signless odd-cycle spectrum](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/signless_laplacian_odd_cycle_klein.out): integral signlessness vs binary parity.
- [Mixed row-column Smith register](https://github.com/eliottcassidy2000/abstract-structures/commit/d06f1b807dee7b1d3e081d47690a6888fd91d365): the missing intersection direction retained across charts.
- [Earlier uniform pair parity trades](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-crypto188-even-clique-pair-parity-minimum-trades.md): exact split between signed and parity circuits.

This rules out an obstruction based merely on excluding nonbipartite cubic square dependencies, even when the interval starts at an actual prime. It is neither a proof nor a disproof of the absence of prime-free Andrica intervals.
