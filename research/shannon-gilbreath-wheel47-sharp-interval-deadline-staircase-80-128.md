# Sharp interval acquisition staircase, every row80–128

Extend the [row80 fourteen-bit theorem](https://github.com/eliottcassidy2000/math/blob/3a0074b5208ef106277df3ff91ca1dc3de946cb6/research/shannon-gilbreath-wheel47-row80-sharp-fourteen-interval-bits.md) and [raw acquisition staircase](https://github.com/eliottcassidy2000/math/blob/7b6a9c5b8febd6dab446687de0372ace531ddcf0/research/heraclitus-gilbreath-wheel47-exact-read-deadline-and-erasure-staircase.md). In the 262,144 prime half-gap fixture with standard coarse bands, parities and full 47-wheel, the exact minimum interval reads to certify the actual integer row is:

| Depth | Optimal interval bits |
|---|---:|
| 80–83 | 14 |
| 84–87 | 13 |
| 88–89 | 10 |
| 90–91 | 8 |
| 92–93 | 7 |
| 94–95 | 6 |
| 96 | 4 |
| 97–113 | 3 |
| 114–115 | 2 |
| 116–127 | 1 |
| 128 | 0 |

Every lower bound holds even for adaptive protocols and exact interval sums. Every upper bound uses fixed yes/no mod3 equality to reference interval sums, without exact raw magnitudes or direct endpoint readings. In particular row110 needs 3, not 4 raw reads; row116 needs one. The staircase is monotone because agreement at a row implies agreement at every later row.

## Named independent certificates at the endpoints of each plateau

For upper bounds at the earliest row in each plateau, record a bank of cut layers with possible displacement signs ±1 (in units of two half-gaps). Pair every positive cut with a different negative cut; any extra negative cuts use layer0. Ask whether the sum in each resulting half-open interval has the actual residue mod3. At a positive cut possible displacement is {0,+2}, at a negative cut {0,−2}; thus agreement pins both endpoints. Every bad local choice shifts a named mark and so fails the bank.

For lower bounds at the latest row in each plateau, the listed pure negative edit supports are independently selectable across the named live groups. A group with two supports lists the coalescence depth of their union as the last number; the two individually and their union are bad at the plateau end and have disjoint shifted cut ranges. Across independent groups, no nonempty combination can cancel. Every exact interval asks equality between two shift indicators or an indicator and neutral zero. The query graph must connect every switch to zero on the actual transcript; otherwise a disconnected component can move together. With k independent witnesses this requires k interval questions.

```js
const plateaus=[
 {
  "a": 80,
  "b": 83,
  "k": 14,
  "bank": [
   [
    31554,
    -1
   ],
   [
    99445,
    -1
   ],
   [
    100985,
    -1
   ],
   [
    104065,
    1
   ],
   [
    104073,
    -1
   ],
   [
    104077,
    1
   ],
   [
    126171,
    1
   ],
   [
    141332,
    -1
   ],
   [
    149679,
    -1
   ],
   [
    149687,
    1
   ],
   [
    152542,
    -1
   ],
   [
    157674,
    1
   ],
   [
    161438,
    -1
   ],
   [
    161445,
    1
   ],
   [
    163628,
    1
   ],
   [
    189715,
    -1
   ],
   [
    202317,
    -1
   ],
   [
    224659,
    -1
   ],
   [
    225278,
    1
   ],
   [
    225965,
    1
   ],
   [
    225970,
    1
   ],
   [
    235564,
    -1
   ],
   [
    235590,
    -1
   ],
   [
    235563,
    1
   ],
   [
    256419,
    -1
   ]
  ],
  "witness": [
   [
    751,
    [
     31553,
     31554
    ]
   ],
   [
    2423,
    [
     99444,
     99445
    ]
   ],
   [
    2456,
    [
     100984,
     100985
    ]
   ],
   [
    2532,
    [
     104072,
     104073
    ]
   ],
   [
    3449,
    [
     141331,
     141332
    ]
   ],
   [
    3667,
    [
     149678,
     149679
    ]
   ],
   [
    3740,
    [
     152541,
     152542,
     152547,
     152548
    ]
   ],
   [
    3972,
    [
     161437,
     161438
    ]
   ],
   [
    4652,
    [
     189714,
     189715
    ]
   ],
   [
    4946,
    [
     202316,
     202317
    ]
   ],
   [
    5491,
    [
     224658,
     224659
    ]
   ],
   [
    5732,
    [
     235563,
     235564
    ],
    [
     235589,
     235590
    ],
    96
   ],
   [
    6239,
    [
     256418,
     256419
    ]
   ]
  ]
 },
 {
  "a": 84,
  "b": 87,
  "k": 13,
  "bank": [
   [
    31554,
    -1
   ],
   [
    99445,
    -1
   ],
   [
    100985,
    -1
   ],
   [
    104065,
    1
   ],
   [
    104073,
    -1
   ],
   [
    104077,
    1
   ],
   [
    141332,
    -1
   ],
   [
    149679,
    -1
   ],
   [
    149687,
    1
   ],
   [
    152542,
    -1
   ],
   [
    157674,
    1
   ],
   [
    161438,
    -1
   ],
   [
    189715,
    -1
   ],
   [
    202317,
    -1
   ],
   [
    224659,
    -1
   ],
   [
    225278,
    1
   ],
   [
    235564,
    -1
   ],
   [
    235563,
    1
   ],
   [
    256419,
    -1
   ]
  ],
  "witness": [
   [
    751,
    [
     31553,
     31554
    ]
   ],
   [
    2423,
    [
     99444,
     99445
    ]
   ],
   [
    2456,
    [
     100984,
     100985
    ]
   ],
   [
    2532,
    [
     104072,
     104073
    ]
   ],
   [
    3449,
    [
     141331,
     141332
    ]
   ],
   [
    3667,
    [
     149678,
     149679
    ]
   ],
   [
    3740,
    [
     152541,
     152542,
     152547,
     152548
    ]
   ],
   [
    3972,
    [
     161437,
     161438
    ]
   ],
   [
    4652,
    [
     189714,
     189715
    ]
   ],
   [
    4946,
    [
     202316,
     202317
    ]
   ],
   [
    5491,
    [
     224658,
     224659
    ]
   ],
   [
    5732,
    [
     235563,
     235564
    ]
   ],
   [
    6239,
    [
     256418,
     256419
    ]
   ]
  ]
 },
 {
  "a": 88,
  "b": 89,
  "k": 10,
  "bank": [
   [
    31554,
    -1
   ],
   [
    100985,
    -1
   ],
   [
    104065,
    1
   ],
   [
    104073,
    -1
   ],
   [
    141332,
    -1
   ],
   [
    149679,
    -1
   ],
   [
    149687,
    1
   ],
   [
    157674,
    1
   ],
   [
    189715,
    -1
   ],
   [
    202317,
    -1
   ],
   [
    224659,
    -1
   ],
   [
    225278,
    1
   ],
   [
    235564,
    -1
   ],
   [
    256419,
    -1
   ]
  ],
  "witness": [
   [
    751,
    [
     31553,
     31554
    ]
   ],
   [
    2456,
    [
     100984,
     100985
    ]
   ],
   [
    2532,
    [
     104072,
     104073
    ]
   ],
   [
    3449,
    [
     141331,
     141332
    ]
   ],
   [
    3667,
    [
     149678,
     149679
    ]
   ],
   [
    4652,
    [
     189714,
     189715
    ]
   ],
   [
    4946,
    [
     202316,
     202317
    ]
   ],
   [
    5491,
    [
     224658,
     224659
    ]
   ],
   [
    5732,
    [
     235563,
     235564
    ]
   ],
   [
    6239,
    [
     256418,
     256419
    ]
   ]
  ]
 },
 {
  "a": 90,
  "b": 91,
  "k": 8,
  "bank": [
   [
    31554,
    -1
   ],
   [
    104065,
    1
   ],
   [
    104073,
    -1
   ],
   [
    141332,
    -1
   ],
   [
    149679,
    -1
   ],
   [
    149687,
    1
   ],
   [
    157674,
    1
   ],
   [
    189715,
    -1
   ],
   [
    202317,
    -1
   ],
   [
    224659,
    -1
   ],
   [
    235564,
    -1
   ]
  ],
  "witness": [
   [
    751,
    [
     31553,
     31554
    ]
   ],
   [
    2532,
    [
     104072,
     104073
    ]
   ],
   [
    3449,
    [
     141331,
     141332
    ]
   ],
   [
    3667,
    [
     149678,
     149679
    ]
   ],
   [
    4652,
    [
     189714,
     189715
    ]
   ],
   [
    4946,
    [
     202316,
     202317
    ]
   ],
   [
    5491,
    [
     224658,
     224659
    ]
   ],
   [
    5732,
    [
     235563,
     235564
    ]
   ]
  ]
 },
 {
  "a": 92,
  "b": 93,
  "k": 7,
  "bank": [
   [
    31554,
    -1
   ],
   [
    104065,
    1
   ],
   [
    104073,
    -1
   ],
   [
    141332,
    -1
   ],
   [
    149679,
    -1
   ],
   [
    149687,
    1
   ],
   [
    157674,
    1
   ],
   [
    202317,
    -1
   ],
   [
    224659,
    -1
   ],
   [
    235564,
    -1
   ]
  ],
  "witness": [
   [
    751,
    [
     31553,
     31554
    ]
   ],
   [
    2532,
    [
     104072,
     104073
    ]
   ],
   [
    3449,
    [
     141331,
     141332
    ]
   ],
   [
    3667,
    [
     149678,
     149679
    ]
   ],
   [
    4946,
    [
     202316,
     202317
    ]
   ],
   [
    5491,
    [
     224658,
     224659
    ]
   ],
   [
    5732,
    [
     235563,
     235564
    ]
   ]
  ]
 },
 {
  "a": 94,
  "b": 95,
  "k": 6,
  "bank": [
   [
    31554,
    -1
   ],
   [
    104065,
    1
   ],
   [
    104073,
    -1
   ],
   [
    149679,
    -1
   ],
   [
    149687,
    1
   ],
   [
    157674,
    1
   ],
   [
    202317,
    -1
   ],
   [
    224659,
    -1
   ],
   [
    235564,
    -1
   ]
  ],
  "witness": [
   [
    751,
    [
     31553,
     31554
    ]
   ],
   [
    2532,
    [
     104072,
     104073
    ]
   ],
   [
    3667,
    [
     149678,
     149679
    ]
   ],
   [
    4946,
    [
     202316,
     202317
    ]
   ],
   [
    5491,
    [
     224658,
     224659
    ]
   ],
   [
    5732,
    [
     235563,
     235564
    ]
   ]
  ]
 },
 {
  "a": 96,
  "b": 96,
  "k": 4,
  "bank": [
   [
    31554,
    -1
   ],
   [
    104065,
    1
   ],
   [
    149679,
    -1
   ],
   [
    149687,
    1
   ],
   [
    157674,
    1
   ],
   [
    202317,
    -1
   ],
   [
    224659,
    -1
   ]
  ],
  "witness": [
   [
    751,
    [
     31553,
     31554
    ]
   ],
   [
    3667,
    [
     149678,
     149679
    ]
   ],
   [
    4946,
    [
     202316,
     202317
    ]
   ],
   [
    5491,
    [
     224658,
     224659
    ]
   ]
  ]
 },
 {
  "a": 97,
  "b": 113,
  "k": 3,
  "bank": [
   [
    104065,
    1
   ],
   [
    149687,
    1
   ],
   [
    149679,
    -1
   ],
   [
    202317,
    -1
   ],
   [
    224659,
    -1
   ]
  ],
  "witness": [
   [
    3667,
    [
     149678,
     149680
    ]
   ],
   [
    4946,
    [
     202315,
     202317
    ]
   ],
   [
    5491,
    [
     224658,
     224659
    ]
   ]
  ]
 },
 {
  "a": 114,
  "b": 115,
  "k": 2,
  "bank": [
   [
    149679,
    -1
   ],
   [
    149686,
    1
   ],
   [
    224659,
    -1
   ]
  ],
  "witness": [
   [
    3667,
    [
     149678,
     149680
    ]
   ],
   [
    5491,
    [
     224658,
     224659
    ]
   ]
  ]
 },
 {
  "a": 116,
  "b": 127,
  "k": 1,
  "bank": [
   [
    149686,
    1
   ],
   [
    224659,
    -1
   ]
  ],
  "witness": [
   [
    5491,
    [
     224658,
     224659
    ]
   ]
  ]
 },
 {
  "a": 128,
  "b": 128,
  "k": 0,
  "bank": [],
  "witness": []
 }
];
```

## Verify using the complete finite local ledger

Use the [live-frontier source](https://github.com/eliottcassidy2000/math/blob/be221769285ec7f445a5470a6841f49720cf63b9/research/heraclitus-gilbreath-wheel47-exact-binary-deadline-distribution.md), replacing its cutoff on `late.push` so that it retains *all* 110284 nonempty local choices (as in the linked row80 proof). Name the output v. Execute:
```js
const groups=new Map();
for(const [g,l,E] of v.late){if(!groups.has(g))groups.set(g,new Map());groups.get(g).set(E.join(),l)}
function profile(E){
 let H=0,k=0,S=new Map;
 for(let i=E[0];i<=E.at(-1);i++){if(E[k]===i){H+=v.d[i]/2;k++}if(H)S.set(i+1,H)}
 if(H)throw Error("unbalanced");
 return S;
}
for(const {a,b,k,bank,witness} of plateaus){
 let M=new Map(bank),P=bank.filter(x=>x[1]===1).length,N=bank.filter(x=>x[1]===-1).length;
 if(Math.max(P,N)!==k)throw Error("upper size");
 for(const [g,l,E] of v.late){
  let shifted=false;for(const [c,H] of profile(E))if(M.has(c)){if(M.get(c)!==H)throw Error("sign");shifted=true}
  if(l>a&&!shifted)throw Error("bad choice survived");
 }
 let seen=new Set,w=0;
 for(const item of witness){
  let [g,E,F,life]=item;let choices=F?[E,F,E.concat(F).sort((a,b)=>a-b)]:[E];
  for(let z of choices)if(!(groups.get(g).get(z.join())>b))throw Error("bad witness disappeared");
  for(let z of F?[E,F]:[E]){w++;for(const [c,H] of profile(z)){if(H!==-1||seen.has(c))throw Error("bad independent profile");seen.add(c)}}
 }
 if(w!==k)throw Error("lower size");
}
```
The source groups' independence and disjoint changed-output frontiers are what justify both endpoint arguments. Plateau endpoints furnish all intermediate rows, rather than assuming a monotone optimal bank. These are finite exact data, not a proof of the infinite conjecture.

## Structural takeaway

The larger cut rack at row80 (25 cut marks vs minimal unpaired 24) wins because the interval pairing pays the *larger signed shore*, not the total number of cuts. The lower packing uses same-sign switches, not raw edit support size. Thus the order-eight obstruction, named cuts, and bilinear endpoint comparison admit a common combinatorial language.
