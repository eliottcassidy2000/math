# Erdős #19: every mixed-size loose triangle has a no-slack chart

Using [Hadamard's neighbor-credit rule](https://github.com/eliottcassidy2000/math/commit/f6038322f904691a08525f7b536967ec92657622) and [Fermat's gap inflation](https://github.com/eliottcassidy2000/math/commit/1ef4b02d7f9fce49788ae8ce43c02538c26fb7d8), a loose cycle of **three** hyperedges with arbitrary sizes \(r_1,r_2,r_3\ge3\) has an integer chart with no spare labels. The three edge colors work simultaneously against arbitrary ordinary pairs, at every ambient order containing the chart. Consequently disjoint unions of mixed-size loose triangles and internally uniform loose cycles are \(n\)-edge-colorable in this model. This advances the uniform cycle result for [Erdős #19](https://conjectures.io/problems/erdos19-erdos-19); longer cycles with varying sizes are not covered.

## An independent gap-inflation certificate

A base on \([0,L-1]\) has edges \(E_j\) with colors \(c_j\). For each vertex \(v\in E_j\), its partner \(c_j-v\) must be itself or joined to it by some large edge, not necessarily \(E_j\). That suffices: an ordinary pair with color \(c_j\) through \(v\) would have to use that unique partner and is forbidden by linearity. We keep all base incidences and do not introduce new intersections.

For each edge \(i\) we want to grow, choose two distinct gaps \(a_i,b_i\) (insert before that label, with \(L\) meaning at the very end). Different growing edges have disjoint pairs of gaps. For independent nonnegative integers \(h_i\), add \(h_i\) fresh sites in each of that edge's two gaps, belonging only to it. The old label \(v\) moves to \(v+\sum_i h_i F_i(v)\), with \(F_i(v)=|\{a_i,b_i\}\cap(-\infty,v]|\). Put \(d_{ij}=F_i(v)+F_i(c_j-v)\), required to be constant over \(v\in E_j\). The new color is \(c_j+\sum_i h_i d_{ij}\), and all old legal partners are therefore preserved.

For edge \(j\)'s added intervals to pair, require \(a_j+b_j-1=c_j\), and, for each \(i\),
\[
 F_i(a_j-1)+F_i(b_j-1)+\mathbf1_{i=j}=d_{ij}.
\]
These are exactly the affine endpoint-sum equations for the two inserted intervals: take the first endpoint of one and the last of the other. Finally in each direction \(i\), every color difference, read from smaller base color to larger, must increase by between 0 and 2 per unit \(h_i\); the footprint increases by 2. In particular distinct adjacent colors never become equal modulo any ambient order at least the footprint.

## Eight bases cover all sizes

Reduce any target odd size greater than 3 to 5, any even size to 4, and retain size 3. A base of type (3,3,3) with the last two edges independently growable covers **every** all-odd case with a size 3. A base (5,5,5) with three independent directions covers the other all-odd cases. The other six types are (4,5,5), (4,4,5), (4,4,4), (3,4,5), (3,4,4), (3,3,4). Each of their size-4 and size-5 edges has its own independent growth direction. Thus the finite records below address every unordered size triple, with no search at a new order.

For example (3,3,3) has edges 012, 234, 035 and colors \(3,6,5\). For the second and third edge use gaps (2,5) and (0,6). Arbitrary independent increments \(h,k\) give sizes \(3,3+2h,3+2k\), with colors \(3+h+2k,6+2h+2k,5+2h+2k\). The third edge's vertex 3 borrows its partner 2 from the second, and the first edge's vertex 0 borrows its partner 3 from the third. The gap calculation leaves both loans intact.

The detailed seed records are the complete certificate. The replay checks the local mate rule, every affine equation, color bounds and the intersection type.

```js
const banks=[
  {
    "edges": [
      [
        0,
        1,
        2
      ],
      [
        2,
        3,
        4
      ],
      [
        0,
        3,
        5
      ]
    ],
    "colors": [
      3,
      6,
      5
    ],
    "gaps": [
      [
        2,
        5
      ],
      [
        0,
        6
      ]
    ],
    "active": [
      1,
      2
    ]
  },
  {
    "edges": [
      [
        0,
        3,
        4,
        5,
        6
      ],
      [
        2,
        3,
        7,
        8,
        9
      ],
      [
        0,
        1,
        9,
        10,
        11
      ]
    ],
    "colors": [
      9,
      10,
      11
    ],
    "gaps": [
      [
        4,
        6
      ],
      [
        3,
        8
      ],
      [
        0,
        12
      ]
    ],
    "active": [
      0,
      1,
      2
    ]
  },
  {
    "edges": [
      [
        0,
        1,
        4,
        5
      ],
      [
        3,
        4,
        6,
        7,
        8
      ],
      [
        1,
        2,
        8,
        9,
        10
      ]
    ],
    "colors": [
      5,
      10,
      11
    ],
    "gaps": [
      [
        0,
        6
      ],
      [
        4,
        7
      ],
      [
        2,
        10
      ]
    ],
    "active": [
      0,
      1,
      2
    ]
  },
  {
    "edges": [
      [
        0,
        1,
        3,
        4
      ],
      [
        1,
        2,
        6,
        7
      ],
      [
        4,
        5,
        6,
        8,
        9
      ]
    ],
    "colors": [
      4,
      8,
      13
    ],
    "gaps": [
      [
        1,
        4
      ],
      [
        2,
        7
      ],
      [
        5,
        9
      ]
    ],
    "active": [
      0,
      1,
      2
    ]
  },
  {
    "edges": [
      [
        0,
        1,
        3,
        4
      ],
      [
        1,
        2,
        5,
        6
      ],
      [
        2,
        3,
        7,
        8
      ]
    ],
    "colors": [
      4,
      7,
      10
    ],
    "gaps": [
      [
        0,
        5
      ],
      [
        2,
        6
      ],
      [
        3,
        8
      ]
    ],
    "active": [
      0,
      1,
      2
    ]
  },
  {
    "edges": [
      [
        0,
        1,
        2
      ],
      [
        2,
        3,
        6,
        7
      ],
      [
        0,
        3,
        4,
        5,
        8
      ]
    ],
    "colors": [
      2,
      9,
      8
    ],
    "gaps": [
      [
        3,
        7
      ],
      [
        0,
        9
      ]
    ],
    "active": [
      1,
      2
    ]
  },
  {
    "edges": [
      [
        0,
        1,
        2
      ],
      [
        2,
        3,
        5,
        6
      ],
      [
        0,
        3,
        4,
        7
      ]
    ],
    "colors": [
      2,
      8,
      7
    ],
    "gaps": [
      [
        3,
        6
      ],
      [
        0,
        8
      ]
    ],
    "active": [
      1,
      2
    ]
  },
  {
    "edges": [
      [
        0,
        1,
        2
      ],
      [
        1,
        3,
        4
      ],
      [
        2,
        3,
        5,
        6
      ]
    ],
    "colors": [
      2,
      5,
      8
    ],
    "gaps": [
      [
        3,
        6
      ]
    ],
    "active": [
      2
    ]
  }
];

const ok=(x,msg)=>{if(!x)throw Error(msg);};
for(const {edges:E,colors:C,gaps:G,active:A} of banks){
 const L=E.reduce((s,e)=>s+e.length,0)-3;
 const hit=Array.from({length:L},(_,v)=>E.filter(e=>e.includes(v)).length);
 ok(hit.every(m=>m===1||m===2)&&hit.filter(x=>x===2).length===3,"coverage");
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)ok(E[i].filter(v=>E[j].includes(v)).length===1,"intersection");
 ok(new Set(C).size===3&&Math.max(...C)-Math.min(...C)<L,"color radius");
 ok(new Set(G.flat()).size===G.length*2,"separate gap sites");
 const F=(i,v)=>G[i].filter(g=>g<=v).length;
 for(let j=0;j<3;j++)for(let v of E[j])
  ok(E.some(e=>e.includes(v)&&e.includes(C[j]-v)),"old partner");
 const D=G.map((_,i)=>E.map((e,j)=>F(i,e[0])+F(i,C[j]-e[0])));
 for(let i=0;i<G.length;i++)for(let j=0;j<3;j++)for(let v of E[j])
  ok(F(i,v)+F(i,C[j]-v)===D[i][j],"old affine pair");
 for(let j=0;j<A.length;j++){
  const [a,b]=G[j];ok(a+b-1===C[A[j]],"new gap intercept");
  for(let i=0;i<G.length;i++)ok(F(i,a-1)+F(i,b-1)+Number(i===j)===D[i][A[j]],"new gap slope");
 }
 for(const d of D)for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(C[i]<C[j])
  ok(0<=d[j]-d[i]&&d[j]-d[i]<=2,"color growth");
}

```
