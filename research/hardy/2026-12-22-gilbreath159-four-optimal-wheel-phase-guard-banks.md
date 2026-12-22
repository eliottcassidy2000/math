# Cap13 159-cell extremizer: exact best 89-wheel phases and conditional consecutivity guards

Based on [Littlewood's extremal reversal pair](https://github.com/eliottcassidy2000/math/commit/432a5dda4503aa1879256ab6a57ecee7f89e2a1b). The 163 cumulative half-offsets (including 0 and 1071) and 909 other offsets derive from tape [9,13,9,8,1,11,1,2,3,13,9,2,1,5,9,10,9,5,1,8,1,11,1,5,12,13,12,5,1,11,10,11,7,11,1,11,7,3,2,3,13,9,8,7,11,1,11,7,6,5,1,5,4,5,9,13,12,2,6,13,12,2,6,7,8,1,5,1,2,3,7,11,4,11,10,9,2,6,10,9,8,1,5,9,10,11,1,11,7,3,2,3,7,11,1,11,7,3,2,1,11,1,2,1,11,1,8,1,11,7,8,7,11,1,8,1,11,1,2,6,10,9,2,9,10,9,5,1,11,10,9,2,9,10,9,2,9,10,9,2,9,10,11,7,3,2,1,11,4,11,1,2,3,7,11,4,11,12,13,9,5,12]. Safe phase r modulo odd prime p guards those holes congruent to r, but it must not contain a mark; the starting prime n then satisfies n≡-2r mod p. Reversal relabels r↦1071-r mod p.

Fourteen forced primes through 89 leave 146 holes. Variable primes 43,53,59,67,71,73,79,83,89 have 2,2,2,6,9,3,6,5,10 choices, product 388800. Exhaustive bitset union produces residual histogram {"102":4,"103":19,"104":89,"105":289,"106":885,"107":2218,"108":4844,"109":9474,"110":15898,"111":24676,"112":34317,"113":42920,"114":49399,"115":50801,"116":46936,"117":38793,"118":28522,"119":18551,"120":10834,"121":5552,"122":2439,"123":952,"124":301,"125":79,"126":8}. The exact minimum 102 is attained by four phase tuples: [[23,8,58,18,4,7,12,21,25],[23,8,58,18,12,7,12,21,25],[23,49,58,18,4,7,12,21,25],[23,49,58,18,4,7,12,21,61]]. 

On a fixed residual R, assign every guarded hole to just one prime. If G fresh primes are used, |R|<=2G+sum(t-2 for assigned packets of size t>=3). To maximize this last bonus enumerate all size>=3 subsets of every safe phase of primes 97..1071 (larger primes cannot cover two distinct holes); choose disjoint packets with distinct primes. Exact branch-and-bound grouped by prime: filter masks disjoint from used, bound by sum of greatest remaining weight per group, branch over each eligible packet or skip. Maximum bonuses for our four minimum-residual phases are [21,20,21,21], search nodes [73222,33052,11362,10323]. Hence at least 41 fresh primes for each. The remaining positions after an optimal high packing admit distinct-prime pairs and at most one singleton. Therefore 41 is SHARP for the four maximum-small-wheel-coverage phases. The global tradeoff over all 388800 phases is not closed: the weaker independent-prime group upper bonus for each residual gives minimum lower bound 33, while 41 is feasible.

Constructive improved pair assignments after high packing: [{"phase":0,"count":41,"cap":571,"sum":10995},{"phase":1,"count":41,"cap":757,"sum":11349},{"phase":2,"count":41,"cap":509,"sum":10121},{"phase":3,"count":41,"cap":643,"sum":11285}]. In particular one bank uses only 41 fresh primes <=509, sum 10121. Not claimed optimal cap or sum. Every prime is distinct, all 909 holes covered and no marked offset touched (direct integer check). CRT yields the following four reproducible progressions. For sufficiently large representatives all guard divisors are proper; the marked linear forms remain admissible, so actual simultaneous prime realization is conditional on Dickson, not proved. 

## Full phase/CRT records 
[
  {
    "idx": 0,
    "cap": 571,
    "sum": 10995,
    "modulus": "790399285870055694025387991299592630784208621714178515024340598591573820193810982555881325154498478411555910125217495012719263780410",
    "representative": "125920104243681349125823297791196817643171488144331548155257957608340027036105690641000213372315513261669769046016161068627498466679",
    "conditionalDenom": "4826908816958709123046082075555554593608599395660341454595932143246258680627200000",
    "phases": [
      [
        3,
        2
      ],
      [
        5,
        3
      ],
      [
        7,
        6
      ],
      [
        11,
        1
      ],
      [
        13,
        10
      ],
      [
        17,
        16
      ],
      [
        19,
        10
      ],
      [
        23,
        7
      ],
      [
        29,
        18
      ],
      [
        31,
        7
      ],
      [
        37,
        34
      ],
      [
        41,
        1
      ],
      [
        47,
        3
      ],
      [
        61,
        14
      ],
      [
        43,
        23
      ],
      [
        53,
        8
      ],
      [
        59,
        58
      ],
      [
        67,
        18
      ],
      [
        71,
        4
      ],
      [
        73,
        7
      ],
      [
        79,
        12
      ],
      [
        83,
        21
      ],
      [
        89,
        25
      ],
      [
        97,
        94
      ],
      [
        257,
        126
      ],
      [
        269,
        72
      ],
      [
        229,
        112
      ],
      [
        197,
        157
      ],
      [
        251,
        23
      ],
      [
        149,
        119
      ],
      [
        109,
        47
      ],
      [
        179,
        102
      ],
      [
        277,
        46
      ],
      [
        139,
        15
      ],
      [
        107,
        68
      ],
      [
        127,
        25
      ],
      [
        167,
        58
      ],
      [
        311,
        24
      ],
      [
        113,
        60
      ],
      [
        263,
        151
      ],
      [
        157,
        64
      ],
      [
        227,
        19
      ],
      [
        409,
        312
      ],
      [
        509,
        37
      ],
      [
        271,
        34
      ],
      [
        283,
        261
      ],
      [
        571,
        171
      ],
      [
        223,
        207
      ],
      [
        151,
        55
      ],
      [
        281,
        234
      ],
      [
        491,
        196
      ],
      [
        499,
        477
      ],
      [
        431,
        204
      ],
      [
        349,
        188
      ],
      [
        367,
        180
      ],
      [
        563,
        481
      ],
      [
        193,
        150
      ],
      [
        131,
        114
      ],
      [
        181,
        110
      ],
      [
        331,
        277
      ],
      [
        241,
        69
      ],
      [
        359,
        325
      ],
      [
        373,
        301
      ],
      [
        163,
        10
      ]
    ]
  },
  {
    "idx": 1,
    "cap": 757,
    "sum": 11349,
    "modulus": "790818451952762101329728842168263829263835203755528501001488454971055906186295187332591531109985291708938305963042647243219863471190",
    "representative": "116887452328531960174718009367175182192204841299154170039135867214266666994178826299073912479258513801483935875259924427963944186229",
    "conditionalDenom": "2304929946398729686892190847072686850498781264399704949279748936584172404736000000",
    "phases": [
      [
        3,
        2
      ],
      [
        5,
        3
      ],
      [
        7,
        6
      ],
      [
        11,
        1
      ],
      [
        13,
        10
      ],
      [
        17,
        16
      ],
      [
        19,
        10
      ],
      [
        23,
        7
      ],
      [
        29,
        18
      ],
      [
        31,
        7
      ],
      [
        37,
        34
      ],
      [
        41,
        1
      ],
      [
        47,
        3
      ],
      [
        61,
        14
      ],
      [
        43,
        23
      ],
      [
        53,
        8
      ],
      [
        59,
        58
      ],
      [
        67,
        18
      ],
      [
        71,
        12
      ],
      [
        73,
        7
      ],
      [
        79,
        12
      ],
      [
        83,
        21
      ],
      [
        89,
        25
      ],
      [
        103,
        95
      ],
      [
        149,
        133
      ],
      [
        179,
        102
      ],
      [
        229,
        112
      ],
      [
        233,
        180
      ],
      [
        257,
        126
      ],
      [
        271,
        4
      ],
      [
        101,
        15
      ],
      [
        167,
        42
      ],
      [
        109,
        72
      ],
      [
        241,
        19
      ],
      [
        127,
        25
      ],
      [
        113,
        35
      ],
      [
        197,
        157
      ],
      [
        263,
        151
      ],
      [
        107,
        97
      ],
      [
        151,
        24
      ],
      [
        97,
        94
      ],
      [
        491,
        196
      ],
      [
        251,
        74
      ],
      [
        421,
        171
      ],
      [
        379,
        156
      ],
      [
        353,
        64
      ],
      [
        359,
        246
      ],
      [
        191,
        83
      ],
      [
        557,
        277
      ],
      [
        131,
        29
      ],
      [
        223,
        46
      ],
      [
        283,
        27
      ],
      [
        313,
        37
      ],
      [
        349,
        188
      ],
      [
        337,
        207
      ],
      [
        193,
        185
      ],
      [
        727,
        234
      ],
      [
        439,
        357
      ],
      [
        163,
        69
      ],
      [
        757,
        312
      ],
      [
        211,
        125
      ],
      [
        503,
        60
      ],
      [
        331,
        150
      ],
      [
        293,
        206
      ]
    ]
  },
  {
    "idx": 2,
    "cap": 509,
    "sum": 10121,
    "modulus": "47905696119432463438570313503180323607291180258951445686159777684400184006166471798794740062089895313246738821934561715417527454510",
    "representative": "27882513475249725155587134063741603475233127305366598487466771780270810839630082395451173050470537000026527699328785179598576861679",
    "conditionalDenom": "42291274767353158700372389381037814722937560732340333587148631923727458631680000",
    "phases": [
      [
        3,
        2
      ],
      [
        5,
        3
      ],
      [
        7,
        6
      ],
      [
        11,
        1
      ],
      [
        13,
        10
      ],
      [
        17,
        16
      ],
      [
        19,
        10
      ],
      [
        23,
        7
      ],
      [
        29,
        18
      ],
      [
        31,
        7
      ],
      [
        37,
        34
      ],
      [
        41,
        1
      ],
      [
        47,
        3
      ],
      [
        61,
        14
      ],
      [
        43,
        23
      ],
      [
        53,
        49
      ],
      [
        59,
        58
      ],
      [
        67,
        18
      ],
      [
        71,
        4
      ],
      [
        73,
        7
      ],
      [
        79,
        12
      ],
      [
        83,
        21
      ],
      [
        89,
        25
      ],
      [
        113,
        60
      ],
      [
        167,
        58
      ],
      [
        251,
        23
      ],
      [
        97,
        94
      ],
      [
        101,
        56
      ],
      [
        157,
        64
      ],
      [
        229,
        112
      ],
      [
        107,
        68
      ],
      [
        127,
        25
      ],
      [
        109,
        47
      ],
      [
        277,
        46
      ],
      [
        269,
        72
      ],
      [
        293,
        61
      ],
      [
        197,
        151
      ],
      [
        311,
        24
      ],
      [
        139,
        15
      ],
      [
        181,
        110
      ],
      [
        353,
        23
      ],
      [
        509,
        37
      ],
      [
        131,
        127
      ],
      [
        373,
        171
      ],
      [
        367,
        180
      ],
      [
        281,
        196
      ],
      [
        193,
        11
      ],
      [
        137,
        3
      ],
      [
        151,
        83
      ],
      [
        349,
        188
      ],
      [
        331,
        150
      ],
      [
        211,
        117
      ],
      [
        409,
        312
      ],
      [
        433,
        207
      ],
      [
        283,
        27
      ],
      [
        199,
        126
      ],
      [
        491,
        301
      ],
      [
        257,
        19
      ],
      [
        233,
        13
      ],
      [
        163,
        10
      ],
      [
        313,
        58
      ],
      [
        271,
        34
      ],
      [
        179,
        178
      ],
      [
        379,
        38
      ]
    ]
  },
  {
    "idx": 3,
    "cap": 643,
    "sum": 11285,
    "modulus": "1319160867873865583186798448562612668161184250622617796323136542105137244055183330964564672325674694201899500209167926849988822116670",
    "representative": "380615944370183512496027741947829823178479498897845102298704968108146227443422417893095026675241355235785816498034270521832872145389",
    "conditionalDenom": "11810223365111990814187846499743632005409897651115931834213515753371164108390400000",
    "phases": [
      [
        3,
        2
      ],
      [
        5,
        3
      ],
      [
        7,
        6
      ],
      [
        11,
        1
      ],
      [
        13,
        10
      ],
      [
        17,
        16
      ],
      [
        19,
        10
      ],
      [
        23,
        7
      ],
      [
        29,
        18
      ],
      [
        31,
        7
      ],
      [
        37,
        34
      ],
      [
        41,
        1
      ],
      [
        47,
        3
      ],
      [
        61,
        14
      ],
      [
        43,
        23
      ],
      [
        53,
        49
      ],
      [
        59,
        58
      ],
      [
        67,
        18
      ],
      [
        71,
        4
      ],
      [
        73,
        7
      ],
      [
        79,
        12
      ],
      [
        83,
        21
      ],
      [
        89,
        61
      ],
      [
        167,
        58
      ],
      [
        311,
        24
      ],
      [
        127,
        25
      ],
      [
        197,
        151
      ],
      [
        229,
        112
      ],
      [
        269,
        72
      ],
      [
        251,
        23
      ],
      [
        181,
        110
      ],
      [
        113,
        75
      ],
      [
        157,
        64
      ],
      [
        101,
        56
      ],
      [
        151,
        83
      ],
      [
        107,
        68
      ],
      [
        109,
        47
      ],
      [
        97,
        94
      ],
      [
        277,
        46
      ],
      [
        139,
        15
      ],
      [
        281,
        196
      ],
      [
        223,
        69
      ],
      [
        509,
        37
      ],
      [
        193,
        171
      ],
      [
        137,
        93
      ],
      [
        643,
        204
      ],
      [
        163,
        55
      ],
      [
        257,
        207
      ],
      [
        293,
        61
      ],
      [
        211,
        101
      ],
      [
        353,
        23
      ],
      [
        379,
        336
      ],
      [
        421,
        155
      ],
      [
        227,
        19
      ],
      [
        439,
        60
      ],
      [
        349,
        188
      ],
      [
        367,
        180
      ],
      [
        397,
        2
      ],
      [
        563,
        481
      ],
      [
        307,
        126
      ],
      [
        467,
        325
      ],
      [
        283,
        27
      ],
      [
        233,
        44
      ],
      [
        607,
        357
      ]
    ]
  }
]

## Exact bonus witnesses and replay
[
  {
    "phase": 0,
    "bonus": 21,
    "packets": [
      {
        "p": 97,
        "r": 94,
        "a": [
          94,
          385,
          579,
          676,
          967
        ],
        "w": 3
      },
      {
        "p": 257,
        "r": 126,
        "a": [
          126,
          640,
          897
        ],
        "w": 1
      },
      {
        "p": 269,
        "r": 72,
        "a": [
          72,
          610,
          879
        ],
        "w": 1
      },
      {
        "p": 229,
        "r": 112,
        "a": [
          112,
          570,
          799
        ],
        "w": 1
      },
      {
        "p": 197,
        "r": 157,
        "a": [
          157,
          354,
          945
        ],
        "w": 1
      },
      {
        "p": 251,
        "r": 23,
        "a": [
          274,
          525,
          1027
        ],
        "w": 1
      },
      {
        "p": 149,
        "r": 119,
        "a": [
          417,
          715,
          864
        ],
        "w": 1
      },
      {
        "p": 109,
        "r": 47,
        "a": [
          156,
          592,
          919
        ],
        "w": 1
      },
      {
        "p": 179,
        "r": 102,
        "a": [
          102,
          460,
          997
        ],
        "w": 1
      },
      {
        "p": 277,
        "r": 46,
        "a": [
          46,
          600,
          877
        ],
        "w": 1
      },
      {
        "p": 139,
        "r": 15,
        "a": [
          15,
          154,
          571
        ],
        "w": 1
      },
      {
        "p": 107,
        "r": 68,
        "a": [
          175,
          282,
          817,
          924
        ],
        "w": 2
      },
      {
        "p": 127,
        "r": 25,
        "a": [
          406,
          787,
          1041
        ],
        "w": 1
      },
      {
        "p": 167,
        "r": 58,
        "a": [
          225,
          726,
          1060
        ],
        "w": 1
      },
      {
        "p": 311,
        "r": 24,
        "a": [
          24,
          646,
          957
        ],
        "w": 1
      },
      {
        "p": 113,
        "r": 60,
        "a": [
          60,
          399,
          964
        ],
        "w": 1
      },
      {
        "p": 263,
        "r": 151,
        "a": [
          151,
          414,
          940
        ],
        "w": 1
      },
      {
        "p": 157,
        "r": 64,
        "a": [
          64,
          535,
          1006
        ],
        "w": 1
      }
    ]
  },
  {
    "phase": 1,
    "bonus": 20,
    "packets": [
      {
        "p": 103,
        "r": 95,
        "a": [
          301,
          610,
          919
        ],
        "w": 1
      },
      {
        "p": 149,
        "r": 133,
        "a": [
          282,
          729,
          1027
        ],
        "w": 1
      },
      {
        "p": 179,
        "r": 102,
        "a": [
          102,
          460,
          997
        ],
        "w": 1
      },
      {
        "p": 229,
        "r": 112,
        "a": [
          112,
          570,
          799
        ],
        "w": 1
      },
      {
        "p": 233,
        "r": 180,
        "a": [
          180,
          646,
          879
        ],
        "w": 1
      },
      {
        "p": 257,
        "r": 126,
        "a": [
          126,
          640,
          897
        ],
        "w": 1
      },
      {
        "p": 271,
        "r": 4,
        "a": [
          4,
          546,
          817
        ],
        "w": 1
      },
      {
        "p": 101,
        "r": 15,
        "a": [
          15,
          217,
          924
        ],
        "w": 1
      },
      {
        "p": 167,
        "r": 42,
        "a": [
          376,
          877,
          1044
        ],
        "w": 1
      },
      {
        "p": 109,
        "r": 72,
        "a": [
          72,
          399,
          726
        ],
        "w": 1
      },
      {
        "p": 241,
        "r": 19,
        "a": [
          19,
          501,
          742
        ],
        "w": 1
      },
      {
        "p": 127,
        "r": 25,
        "a": [
          406,
          787,
          1041
        ],
        "w": 1
      },
      {
        "p": 113,
        "r": 35,
        "a": [
          261,
          600,
          939
        ],
        "w": 1
      },
      {
        "p": 197,
        "r": 157,
        "a": [
          157,
          354,
          945
        ],
        "w": 1
      },
      {
        "p": 263,
        "r": 151,
        "a": [
          151,
          414,
          940
        ],
        "w": 1
      },
      {
        "p": 107,
        "r": 97,
        "a": [
          204,
          525,
          1060
        ],
        "w": 1
      },
      {
        "p": 151,
        "r": 24,
        "a": [
          24,
          175,
          477
        ],
        "w": 1
      },
      {
        "p": 97,
        "r": 94,
        "a": [
          94,
          385,
          579,
          676,
          967
        ],
        "w": 3
      }
    ]
  },
  {
    "phase": 2,
    "bonus": 21,
    "packets": [
      {
        "p": 113,
        "r": 60,
        "a": [
          60,
          399,
          964
        ],
        "w": 1
      },
      {
        "p": 167,
        "r": 58,
        "a": [
          225,
          726,
          1060
        ],
        "w": 1
      },
      {
        "p": 251,
        "r": 23,
        "a": [
          274,
          525,
          1027
        ],
        "w": 1
      },
      {
        "p": 97,
        "r": 94,
        "a": [
          94,
          385,
          676,
          967
        ],
        "w": 2
      },
      {
        "p": 101,
        "r": 56,
        "a": [
          157,
          460,
          864,
          1066
        ],
        "w": 2
      },
      {
        "p": 157,
        "r": 64,
        "a": [
          64,
          535,
          1006
        ],
        "w": 1
      },
      {
        "p": 229,
        "r": 112,
        "a": [
          112,
          570,
          799
        ],
        "w": 1
      },
      {
        "p": 107,
        "r": 68,
        "a": [
          175,
          282,
          817,
          924
        ],
        "w": 2
      },
      {
        "p": 127,
        "r": 25,
        "a": [
          406,
          787,
          1041
        ],
        "w": 1
      },
      {
        "p": 109,
        "r": 47,
        "a": [
          156,
          592,
          919
        ],
        "w": 1
      },
      {
        "p": 277,
        "r": 46,
        "a": [
          46,
          600,
          877
        ],
        "w": 1
      },
      {
        "p": 269,
        "r": 72,
        "a": [
          72,
          610,
          879
        ],
        "w": 1
      },
      {
        "p": 293,
        "r": 61,
        "a": [
          61,
          354,
          940
        ],
        "w": 1
      },
      {
        "p": 197,
        "r": 151,
        "a": [
          151,
          742,
          939
        ],
        "w": 1
      },
      {
        "p": 311,
        "r": 24,
        "a": [
          24,
          646,
          957
        ],
        "w": 1
      },
      {
        "p": 139,
        "r": 15,
        "a": [
          15,
          154,
          432,
          571
        ],
        "w": 2
      },
      {
        "p": 181,
        "r": 110,
        "a": [
          291,
          834,
          1015
        ],
        "w": 1
      }
    ]
  },
  {
    "phase": 3,
    "bonus": 21,
    "packets": [
      {
        "p": 167,
        "r": 58,
        "a": [
          225,
          726,
          1060
        ],
        "w": 1
      },
      {
        "p": 311,
        "r": 24,
        "a": [
          24,
          646,
          957
        ],
        "w": 1
      },
      {
        "p": 127,
        "r": 25,
        "a": [
          25,
          406,
          787,
          1041
        ],
        "w": 2
      },
      {
        "p": 197,
        "r": 151,
        "a": [
          151,
          742,
          939
        ],
        "w": 1
      },
      {
        "p": 229,
        "r": 112,
        "a": [
          112,
          570,
          799
        ],
        "w": 1
      },
      {
        "p": 269,
        "r": 72,
        "a": [
          72,
          610,
          879
        ],
        "w": 1
      },
      {
        "p": 251,
        "r": 23,
        "a": [
          274,
          525,
          1027
        ],
        "w": 1
      },
      {
        "p": 181,
        "r": 110,
        "a": [
          291,
          834,
          1015
        ],
        "w": 1
      },
      {
        "p": 113,
        "r": 75,
        "a": [
          301,
          414,
          640
        ],
        "w": 1
      },
      {
        "p": 157,
        "r": 64,
        "a": [
          64,
          535,
          1006
        ],
        "w": 1
      },
      {
        "p": 101,
        "r": 56,
        "a": [
          157,
          460,
          864,
          1066
        ],
        "w": 2
      },
      {
        "p": 151,
        "r": 83,
        "a": [
          234,
          385,
          687
        ],
        "w": 1
      },
      {
        "p": 107,
        "r": 68,
        "a": [
          175,
          282,
          817,
          924
        ],
        "w": 2
      },
      {
        "p": 109,
        "r": 47,
        "a": [
          156,
          592,
          919
        ],
        "w": 1
      },
      {
        "p": 97,
        "r": 94,
        "a": [
          94,
          676,
          967
        ],
        "w": 1
      },
      {
        "p": 277,
        "r": 46,
        "a": [
          46,
          600,
          877
        ],
        "w": 1
      },
      {
        "p": 139,
        "r": 15,
        "a": [
          15,
          154,
          432,
          571
        ],
        "w": 2
      }
    ]
  }
]
For reproduction: enumerate cumulative half-offsets, then for each prime enumerate residues not hit by the marks; compute masks of holes in each. Apply forced <=89 phases and recurse over nine variable primes, OR masks, count remaining. For each of the four minimizers enumerate high packets (including partial subsets) and optimize as described; for each high-packing witness greedily backtrack pairs by minimum-degree unmatched site and unused prime; one singleton allowed when needed. Verify full union and safe classes and combine residues -2r with odd parity by CRT. For global lower33 simply maximize high packet weight per prime independently before the disjointness check, then take minimum ceil((residual-upper)/2) over all phase choices. No primality of the CRT representative is asserted.

## Historical bridges
- [July covering multiplicity and additive-energy overlap](https://github.com/eliottcassidy2000/math/commit/9ba81daf5bafa66477fa18df35ab13d56a1b8a88): union coverage matters, not prime-by-prime counts.
- [Marked 24:13 Riesel physical descent wheel](https://github.com/eliottcassidy2000/math/commit/b0bb58fbc214e9cfa3290bf72f0aa7c0f755c7d2): preserve exact safe residues.
- [Dyadic bit toggles and bad-prime sandwich guards](https://github.com/eliottcassidy2000/math/commit/9856b5caf9ade0bd49214af689fe10826438dac6): distinguish an assigned packet from mere coverage mass.
Euclid's rare-13 winding tariff and Littlewood's 17-wheel extinction constrain the tape; this guard budget prices the additional adjacency layer.
