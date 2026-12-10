# Every bad Carmichael ray has candidate incidence treewidth at least five

The [odd-component reduction](carmichael_totient_odd_component_reduction_20261210.md) does not permit replacing the entire connected candidate incidence graph by a tree. In fact, every bad ray has a checked K_(5,5) subgraph in that incidence graph. This is about the **static candidate graph**, not the graph of feasible supports; it does not settle the conjecture or exclude more powerful dynamic pruning.

## Forced predecessors

Let m be the unique minimum-cost odd preimage on a bad ray, in the [first-gap formulation](carmichael_totient_first_cost_gap_20261210.md). The budget is K=v₂(φ(m))+1. As before, m contains the squares of 3, 7 and 43. The next closure splits into two cases, following the seed structure of [Ford §7.3](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf):

* If v₃(m)=2, then 13²|m: replace 9 by 13 if 13 is absent (cost +1); if it is present once, remove it and absorb the odd factor 3 (cost −2).
* If v₃(m)≥3, then 19²|m: insert 19 at cost +1 using the odd factor 9 if it is absent; if present once remove it and absorb 9.

Write k for a product of distinct already forced square-primes other than 3. Both branches force q²|m whenever q=1+6k is prime: if absent insert it at cost +1 while dividing by 3k, preserving the old support; if present once remove it and absorb 3k, reducing the cost. The first branch also forces q=1+12k when prime: remove 9 and divide the other retained powers by k, then insert q, giving the same odd target and a net cost increase of one. If q is present once, remove it and absorb 3k instead. The second branch forces q=1+18k in the same way as the 6k rule, using 9k. In all these rules q is larger than every prime used in k. Thus the allowed switches do not accidentally remove the incoming prime.

Apply the checked short lists below. Each branch has twelve forced square-primes besides 3, so the minimum cost is at least 13 and K≥14. Each named forced prime divides u, the odd part of φ(m). The ordered sets P in the replay below have respective sizes seven and five and consist of these forced primes together with 3. Put D=∏_{p∈P}p. In each branch the replay certifies five distinct primes of the form 1+2^j D with j≤14. Each gives a candidate hyperedge containing all of P because D|u. The incidence graph between prime rows and candidate labels therefore contains a K_(|P|,5), and in particular K_(5,5), as a subgraph. Its treewidth is at least five: it has minimum degree five, while any graph with treewidth t has a vertex of degree at most t (reduce a tree decomposition and inspect a leaf bag). Treewidth cannot increase when taking a subgraph.

## Exact replay

The small forced primes are checked by trial division. For the large primes, q−1 is completely factored. For each distinct prime p|q−1, check a^(q−1)=1 mod q and gcd(a^((q−1)/p)−1,q)=1. Consequently the order of that a modulo any prime divisor of q contains the full p-part of q−1. Each prime divisor of q is therefore at least q, proving primality. These are deterministic certificates, not probable-prime flags.

```js
const cases=[
 {
  "seed": [
   7,
   13,
   43
  ],
  "forced": [
   [
    79,
    6,
    [
     13
    ]
   ],
   [
    157,
    12,
    [
     13
    ]
   ],
   [
    547,
    6,
    [
     7,
     13
    ]
   ],
   [
    1093,
    12,
    [
     7,
     13
    ]
   ],
   [
    3613,
    12,
    [
     7,
     43
    ]
   ],
   [
    6709,
    12,
    [
     13,
     43
    ]
   ],
   [
    46957,
    12,
    [
     7,
     13,
     43
    ]
   ],
   [
    3319,
    6,
    [
     7,
     79
    ]
   ],
   [
    6163,
    6,
    [
     13,
     79
    ]
   ]
  ],
  "P": [
   3,
   7,
   13,
   43,
   157,
   547,
   3319
  ],
  "hits": [
   [
    3,
    [
     5,
     2,
     2,
     2,
     2,
     2,
     2,
     2
    ]
   ],
   [
    5,
    [
     11,
     3,
     2,
     2,
     2,
     2,
     2,
     2
    ]
   ],
   [
    6,
    [
     5,
     2,
     3,
     2,
     2,
     2,
     2,
     2
    ]
   ],
   [
    11,
    [
     5,
     2,
     2,
     2,
     2,
     2,
     2,
     2
    ]
   ],
   [
    14,
    [
     5,
     3,
     2,
     2,
     2,
     2,
     2,
     2
    ]
   ]
  ]
 },
 {
  "seed": [
   7,
   19,
   43
  ],
  "forced": [
   [
    127,
    18,
    [
     7
    ]
   ],
   [
    4903,
    6,
    [
     19,
     43
    ]
   ],
   [
    5419,
    18,
    [
     7,
     43
    ]
   ],
   [
    2287,
    18,
    [
     127
    ]
   ],
   [
    14479,
    6,
    [
     19,
     127
    ]
   ],
   [
    98299,
    18,
    [
     43,
     127
    ]
   ],
   [
    101347,
    6,
    [
     7,
     19,
     127
    ]
   ],
   [
    304039,
    18,
    [
     7,
     19,
     127
    ]
   ],
   [
    617767,
    6,
    [
     19,
     5419
    ]
   ]
  ],
  "P": [
   3,
   7,
   19,
   2287,
   5419
  ],
  "hits": [
   [
    6,
    [
     11,
     2,
     2,
     2,
     2,
     2
    ]
   ],
   [
    7,
    [
     5,
     2,
     2,
     2,
     2,
     2
    ]
   ],
   [
    10,
    [
     11,
     2,
     2,
     2,
     2,
     2
    ]
   ],
   [
    11,
    [
     5,
     2,
     3,
     2,
     2,
     2
    ]
   ],
   [
    14,
    [
     11,
     2,
     5,
     2,
     2,
     2
    ]
   ]
  ]
 }
];
const Assert=(x)=>{if(!x)throw Error("certificate");};
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function pow(a,n,q){let x=1n;for(;n;n>>=1n,a=a*a%q)if(n&1n)x=x*a%q;return x;}
for (const [i,c] of cases.entries()){
 const P=new Set([3,...c.seed]);
 Assert([...P].every(prime));
 for(const [q,b,F] of c.forced){
   Assert([6,i===0?12:18].includes(b)&&new Set(F).size===F.length);
   Assert(F.every(p=>p!==3&&P.has(p))&&!P.has(q));
   Assert(q===1+b*F.reduce((a,p)=>a*p,1)&&prime(q));
   P.add(q);
 }
 Assert(P.size===13&&c.P.every(p=>P.has(p)));
 const L=c.P.map(BigInt),D=L.reduce((a,p)=>a*p,1n);
 const F=[2n,...L], seen=new Set();
 Assert(c.hits.length===5&&L.length>=5&&new Set(L).size===L.length);
 for(const [j,bases] of c.hits){
  Assert(1<=j&&j<=14&&!seen.has(j)&&bases.length===F.length);seen.add(j);
  const q=(D<<BigInt(j))+1n;
  for(const [t,b] of bases.entries()){
   const a=BigInt(b);
   Assert(pow(a,q-1n,q)===1n&&gcd(pow(a,(q-1n)/F[t],q)-1n,q)===1n);
  }
  console.log(i+1,j,q.toString());
 }
}
```

A next test is to remove candidates unable to occur in any support within the one-unit budget. Proving a width bound after that pruning, or proving a dense forced core survives it, would be stronger than counting raw candidate labels.
