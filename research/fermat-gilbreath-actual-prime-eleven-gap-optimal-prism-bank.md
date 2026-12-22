# The actual-prime apex needs all 18 reads on eleven half-gaps

Extension of [the overlap/prism theorem](https://github.com/eliottcassidy2000/math/blob/3cecf7f8a2abd952a3337a84f03ba9a177d48af4/research/fermat-gilbreath-overlap-cut-distance-prism-horizon.md). A follow-up research audit supplied the six singleton witnesses on five gaps and a general chain of prisms; here we extend the actual-prime lower bound to eleven gaps with 24 independently verified consecutive-prime windows. This is a fixed nonadaptive observer, not a leading-prime-2 wall theorem.

## The exact budget
Write H_i for the prefix half-gap height. A physical interval (u,v) reads H_v-H_u, once. All ordered prime residues mod 12 are given free. With one wrong interval answer the optimal fixed bank for deciding the interior absolute-difference apex on L=11 half-gaps is **18** reads, even allowing all interval lengths. Lengths 2,3,4 alone suffice. The exact five-gap cost is 9.

Lower bound: for each of the twelve prefix sites j the explicit table below supplies two actual consecutive-prime windows. Every ordered prime residue mod 12 agrees, but the apex differs. The two relative prefix-height lists differ only at j up to a common translation. Consequently the interval answers disagree exactly on edges incident to j. If degree j is at most two, one common transcript is within one lie of both windows. Thus every site must have degree at least three, giving 18. Same argument gives 9 on five gaps. This is also a lower bound with all binary absolute-difference rows given, since their parities are fixed by the mod-12 data. If exact span is given additionally, all interior pairs in the table still agree in span; every selected edge in our bank touches an interior site, so none can individually be removed. This does not claim a global optimum with free exact span.

Upper bound: take the following cubic graph on prefix sites 0,...,11:
```
[[0,2],[0,3],[0,4],[1,3],[1,4],[1,5],[2,5],[2,6],[3,7],[4,8],[5,9],[6,9],[6,10],[7,10],[7,11],[8,10],[8,11],[9,11]]
```
All edges have length 2,3,4. There are exactly twelve cuts of size 3 modulo complementation, and no smaller nontrivial cut (verify all 2047 nontrivial representatives not containing site 11). There are three edge-disjoint paths from 0 to each site. The median of their signed sums recovers the actual prefix height despite one bad edge, hence all half-gaps and the apex. The full length-2/3/4 bank would use 27 reads.

## Arbitrarily long unrestricted construction
On 6k prefix sites take k disjoint triangular prisms, each with the nine length-2/3/4 edges. Across each consecutive boundary delete edges (2,4),(3,5) in left-local coordinates and (0,2),(1,3) in right-local coordinates. Add the four edges from left positions 2,3,4,5 to positions four steps to their right. Cubicity remains; each graph has 9k edges of lengths 2,3,4. Induction proves 3-edge-connectivity: if both old and new sides split, the retained old graph contributes at least one crossing and the new prism contributes at least two (its two deleted edges cannot both lie in a minimum cut, since a prism's size-3 cuts are singleton stars or the triangle-to-triangle cut). If only one side splits, each removed crossing is replaced by at least one new crossing. If both sides are uniform but opposite, all four new edges cross. The left deletion pairs used at successive boundaries are distinct from the already deleted right pairs.

For unrestricted positive integer tapes of length L≥2, and any prescribed coordinatewise residues, the apex-only code has the same minimum distance as the graph-height code. Fix a nontrivial cut and perturb the heights by q times its indicator minus the indicator at 0, where q is a multiple of the residue modulus. The gap direction h is nonconstant (a nonconstant binary indicator on at least three sites cannot have constant increments). Choose a base tape with signed first differences ±2^i, choosing the sign of the i-th first difference to be the sign of (−1)^(L−2−i)(h_(i+1)−h_i) (arbitrary if zero), so the first absolute row is 2^i and all later differences before the final apex are positive. In that open linear chamber the apex directional derivative is a sum of positive binomial weights times |h_(i+1)-h_i|, hence positive. Dilate the base by a sufficiently large integer, add a common positive offset, then round into the prescribed coordinate residues (bounded perturbation); both the base and its fixed cut perturbation remain in the chamber. All and only the cut edges change, and the apex changes. Therefore every cut is a genuine opposite-apex witness. This establishes the 9k optimum on arbitrary positive tapes and sufficiency on primes; the actual-prime lower bound here is proved for k=1,2 only.

## Exact literal certificates
The table contains start primes, consecutive half-gaps, and apices. The replay uses independent trial division of every integer in every window, and tests every interval, not just the selected edges.

```js
const small=[
 {
  "j": 0,
  "starts": [
   293,
   101
  ],
  "tapes": [
   [
    7,
    2,
    1,
    2,
    7
   ],
   [
    1,
    2,
    1,
    2,
    7
   ]
  ],
  "apices": [
   0,
   4
  ]
 },
 {
  "j": 1,
  "starts": [
   4621,
   109
  ],
  "tapes": [
   [
    8,
    1,
    2,
    3,
    1
   ],
   [
    2,
    7,
    2,
    3,
    1
   ]
  ],
  "apices": [
   5,
   1
  ]
 },
 {
  "j": 2,
  "starts": [
   3011,
   2243
  ],
  "tapes": [
   [
    4,
    2,
    7,
    2,
    4
   ],
   [
    4,
    8,
    1,
    2,
    4
   ]
  ],
  "apices": [
   0,
   2
  ]
 },
 {
  "j": 3,
  "starts": [
   2239,
   1567
  ],
  "tapes": [
   [
    2,
    4,
    8,
    1,
    2
   ],
   [
    2,
    4,
    2,
    7,
    2
   ]
  ],
  "apices": [
   2,
   0
  ]
 },
 {
  "j": 4,
  "starts": [
   9431,
   5651
  ],
  "tapes": [
   [
    1,
    2,
    1,
    11,
    1
   ],
   [
    1,
    2,
    1,
    5,
    7
   ]
  ],
  "apices": [
   0,
   2
  ]
 },
 {
  "j": 5,
  "starts": [
   101,
   5
  ],
  "tapes": [
   [
    1,
    2,
    1,
    2,
    7
   ],
   [
    1,
    2,
    1,
    2,
    1
   ]
  ],
  "apices": [
   4,
   0
  ]
 }
];
const eleven=[
 {
  "j": 0,
  "starts": [
   629381,
   6291353
  ],
  "apices": [
   0,
   6
  ],
  "tapes": [
   [
    1,
    9,
    5,
    3,
    6,
    10,
    9,
    8,
    4,
    9,
    2
   ],
   [
    25,
    9,
    5,
    3,
    6,
    10,
    9,
    8,
    4,
    9,
    2
   ]
  ]
 },
 {
  "j": 1,
  "starts": [
   375707,
   4405367
  ],
  "apices": [
   3,
   5
  ],
  "tapes": [
   [
    1,
    17,
    7,
    2,
    6,
    3,
    4,
    6,
    17,
    4,
    8
   ],
   [
    7,
    11,
    7,
    2,
    6,
    3,
    4,
    6,
    17,
    4,
    8
   ]
  ]
 },
 {
  "j": 2,
  "starts": [
   987929,
   1550309
  ],
  "apices": [
   1,
   7
  ],
  "tapes": [
   [
    6,
    15,
    4,
    2,
    4,
    3,
    5,
    7,
    6,
    9,
    5
   ],
   [
    6,
    3,
    16,
    2,
    4,
    3,
    5,
    7,
    6,
    9,
    5
   ]
  ]
 },
 {
  "j": 3,
  "starts": [
   16104467,
   37127147
  ],
  "apices": [
   3,
   5
  ],
  "tapes": [
   [
    15,
    7,
    5,
    40,
    3,
    2,
    9,
    7,
    5,
    3,
    4
   ],
   [
    15,
    7,
    35,
    10,
    3,
    2,
    9,
    7,
    5,
    3,
    4
   ]
  ]
 },
 {
  "j": 4,
  "starts": [
   795703,
   875923
  ],
  "apices": [
   0,
   4
  ],
  "tapes": [
   [
    3,
    2,
    7,
    5,
    12,
    1,
    14,
    1,
    2,
    1,
    2
   ],
   [
    3,
    2,
    7,
    11,
    6,
    1,
    14,
    1,
    2,
    1,
    2
   ]
  ]
 },
 {
  "j": 5,
  "starts": [
   7146691,
   13378231
  ],
  "apices": [
   0,
   4
  ],
  "tapes": [
   [
    3,
    2,
    1,
    2,
    6,
    10,
    2,
    7,
    2,
    9,
    4
   ],
   [
    3,
    2,
    1,
    2,
    12,
    4,
    2,
    7,
    2,
    9,
    4
   ]
  ]
 },
 {
  "j": 6,
  "starts": [
   121349,
   3202229
  ],
  "apices": [
   2,
   0
  ],
  "tapes": [
   [
    1,
    3,
    5,
    1,
    5,
    12,
    9,
    9,
    1,
    3,
    3
   ],
   [
    1,
    3,
    5,
    1,
    5,
    6,
    15,
    9,
    1,
    3,
    3
   ]
  ]
 },
 {
  "j": 7,
  "starts": [
   7396243,
   8859943
  ],
  "apices": [
   0,
   4
  ],
  "tapes": [
   [
    5,
    7,
    3,
    8,
    4,
    3,
    2,
    31,
    2,
    4,
    8
   ],
   [
    5,
    7,
    3,
    8,
    4,
    3,
    14,
    19,
    2,
    4,
    8
   ]
  ]
 },
 {
  "j": 8,
  "starts": [
   12244313,
   12961133
  ],
  "apices": [
   1,
   9
  ],
  "tapes": [
   [
    3,
    1,
    3,
    3,
    5,
    7,
    2,
    15,
    16,
    5,
    13
   ],
   [
    3,
    1,
    3,
    3,
    5,
    7,
    2,
    3,
    28,
    5,
    13
   ]
  ]
 },
 {
  "j": 9,
  "starts": [
   2458303,
   4578883
  ],
  "apices": [
   0,
   2
  ],
  "tapes": [
   [
    9,
    3,
    3,
    5,
    3,
    9,
    1,
    2,
    15,
    3,
    1
   ],
   [
    9,
    3,
    3,
    5,
    3,
    9,
    1,
    2,
    9,
    9,
    1
   ]
  ]
 },
 {
  "j": 10,
  "starts": [
   8942207,
   16689107
  ],
  "apices": [
   4,
   2
  ],
  "tapes": [
   [
    13,
    5,
    7,
    2,
    19,
    5,
    4,
    2,
    3,
    7,
    3
   ],
   [
    13,
    5,
    7,
    2,
    19,
    5,
    4,
    2,
    3,
    1,
    9
   ]
  ]
 },
 {
  "j": 11,
  "starts": [
   145633,
   7498693
  ],
  "apices": [
   4,
   0
  ],
  "tapes": [
   [
    2,
    3,
    9,
    9,
    1,
    3,
    8,
    3,
    6,
    1,
    15
   ],
   [
    2,
    3,
    9,
    9,
    1,
    3,
    8,
    3,
    6,
    1,
    3
   ]
  ]
 }
];
const E=[[0,2],[0,3],[0,4],[1,3],[1,4],[1,5],[2,5],[2,6],[3,7],[4,8],[5,9],[6,9],[6,10],[7,10],[7,11],[8,10],[8,11],[9,11]];
const prime=p=>{if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true};
const apex=x=>{while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]};
for(const w of [...small,...eleven]){
  const P=w.tapes.map((x,b)=>{const p=[w.starts[b]];for(const g of x)p.push(p.at(-1)+2*g);
    for(let q=p[0];q<=p.at(-1);q++)if(prime(q)!==p.includes(q))throw Error("adjacency");return p});
  if(P[0].some((x,i)=>x%12!==P[1][i]%12)||w.tapes.some((x,b)=>apex(x)!==w.apices[b])||w.apices[0]===w.apices[1])throw Error("metadata");
  for(let u=0;u<P[0].length;u++)for(let v=u+1;v<P[0].length;v++)
    if((P[0][v]-P[0][u]!==P[1][v]-P[1][u])!==(u===w.j||v===w.j))throw Error("cut");
}
let min=Infinity,cuts=0;
for(let m=1;m<2048;m++){const k=E.filter(([u,v])=>((m>>u)^(m>>v))&1).length;min=Math.min(min,k);if(k===3)cuts++}
if(min!==3||cuts!==12)throw Error("graph");
```

Discovery used a sieve and matching signatures after omitting one prefix position (normalize at a retained position, retain all ordered mod-12 labels). For the final j=3 witness the starts are 16,104,467 and 37,127,147. A search hash was used only for candidate retrieval; trial division and explicit interval comparisons verify the complete data independent of the hash.

## Transfer
The next coarse-seed task is to *certify the selected 18 interval sums* from divisibility and residue reads, not to assume the cost of one sum equals one raw observation. Euler's [simultaneous cube-fragment matching policy](https://github.com/eliottcassidy2000/math/commit/c56bc51614b907a28767fd9b0927ec09224a9ed3) highlights the different issue of adversarial allocation across interfaces; its matching guarantee does not transfer automatically to numerical sum accuracy. The 18-read equality does not prove indefinite Gilbreath recurrence.
