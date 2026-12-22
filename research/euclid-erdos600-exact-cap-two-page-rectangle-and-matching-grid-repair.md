# Erdős 600: exact cap-two page rectangles and a matching compiler for grid augmentation

2026-12-22. A structural step toward the high-codegree cap-one sector of [Erdős #600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean). Write cap b for graphs in which every edge lies in at least one and at most b triangles. This uses [Heraclitus's near-perfect high-codegree clique packing](https://github.com/eliottcassidy2000/math/blob/1215bda69960bd58fea56c87eb571ced96c165a8/research/heraclitus-erdos600-high-codegree-near-perfect-clique-packing.md), [Hadamard's independently obtained joint grid upgrade](https://github.com/eliottcassidy2000/math/commit/bf688eace8b86d466cc5b87432d137a2c4efe8bc), and [Shannon's common three-reservoir construction](https://github.com/eliottcassidy2000/math/blob/e7011b414331ea9d95f6395caecfc183395d3ccd/research/shannon-erdos600-joint-private-page-grids-and-petal-component-imbalance.md). The new result is an exact rectangular page-capacity formula at cap two and an exact physical matching compiler for add-only splices in an ambient cap-one graph, not a solution of the full adjacent-cap gap conjecture.

## 1. Joint neighborhoods, not merely pairwise

For completeness the independent common-neighborhood argument is simple. Let G have n vertices, minimum degree δ. For every unused set Y of size y≥2sn/δ, sum the number of marked s-subsets in neighborhoods:
    Σ_{B⊂Y, |B|=s}|C(B)| = Σ_v binom(d_Y(v),s)
       ≥ n binom(floor(δ y/n),s).
Discrete convexity of binomial coefficients and the degree sum give the inequality. Each factor in the quotient by binom(y,s) is at least δ/(2n). Thus some B has |C(B)|≥n(δ/(2n))^s. Greedy packing leaves fewer than ceil(2sn/δ) unused sites; the common neighborhoods may overlap. With δ≥n exp(−O_b(sqrt(log n))) in the bounded-gap hypothetical sequence, s=floor((log n)^(1/4)) gives n^(1−o(1)) common vertices for each block, and only exp(O_b(sqrt(log n))) leftover. For s>b and t>b in a selected common neighborhood W of size t, both B and W are independent, because an internal edge would have more than b pages.

## 2. Sharp physical page-grid threshold at cap 1 and cap 2

In any cap-b graph containing such K_(s,t), set a_z=|N(z)∩B| and c_z=|N(z)∩W|. A page vertex z has a_z,c_z>0 and each is at most b: a_z pages occur on each z-W edge, c_z on each z-B edge. The page covers the literal rectangle N_B(z)×N_W(z). Consequently
    st ≤ Σ_z a_z c_z ≤ b² (n−s−t),
    (s+b²)(t+b²) ≤ b²(n+b²).
For cap one the st pages are distinct and each is mapped to exactly one cell (i,j), with exactly one neighbor on each shore. Page vertices in the same row or same column are nonadjacent, since the corresponding shore edge already has its unique page. This makes the private page grid a labelled matrix, not merely its support count.

More generally let M_b(s,t) be the minimum possible number of page vertices outside the two independent shores in a cap-b graph covering every cross edge. Counting the incident page demand at each row and column gives
    M_b(s,t) ≥ max(ceil(s ceil(t/b)/b), ceil(t ceil(s/b)/b)).
It is attained whenever b divides s,t: partition shores into b-sets, add one page per b×b rectangle, no edges among pages. For cap two the stronger rounded lower bound is ALWAYS attained for s,t≥3:
    M_2(s,t) = max(ceil(s ceil(t/2)/2), ceil(t ceil(s/2)/2)).
If either dimension is even a standard disjoint 2×2/2×1 tiling suffices. If s≤t are both odd, write one two-element row-cover per column (a matching plus one extra edge covering the previously unmatched row), giving (s+1)/2 row pairs per column. Choose these covers so every row pair occurs an even number of times overall, except possibly one. Pair its occurrences in distinct columns, creating a 2×2 page for each pair and a 2×1 page for a leftover singleton. Total pages = ceil(t(s+1)/4), the larger lower bound.

Here is an all-size schedule for those covers. If s≡3 mod4, choose the s cyclic translates, on s columns, of the ordinary adjacent row cover (0,1),(2,3),...,(s−3,s−2),(s−1,0). Every adjacent cycle edge appears (s+1)/2 times, even. If s≡1 mod4 (s≥5), start with s−2≡3 mod4 old rows/columns and add the new pair of rows to each old cover; this pair occurs an odd number of times. Add two identical covers of all s rows for the last two columns, contributing even counts. Finally extend from s to any larger odd t by pairs of identical covers. Every column's row cover covers one row twice, and all others once. Thus every B-W edge has one or two pages, and each page-shore edge is supported by its opposite shore of size one or two. The constructed graph is genuinely cap two, with no hidden page vertices. The cap-two square thresholds at sides 3,4,5,6,7,8,9 are 3,4,8,9,14,16,23 pages. The familiar naive 3×3 disjoint rectangle tiling uses 4 pages, while this true overlapping grid uses 3.

## 3. Exact add-only permutation splice in any ambient cap-one graph

Let an arbitrary cap-one host contain the full page grid P={p_ij}. Fix a derangement π on the t columns of W. The simple candidate extension is to add edges
    p_ij -- y_{π(j)}
for chosen cells (i,j), leaving all old edges intact. In an isolated grid ALL st additions are valid at cap2, increasing edge count from 3st to 4st at exactly the same order s+t+st. No retirement, no deleted private page. In an ambient graph a new edge has the guaranteed page x_i and possibly external common neighbors. Importantly, triangles with two new edges are impossible: each page has at most one new link, and all selected pages entering the same new column came from the SAME old column, whose pages are independent. Therefore the pages on any new edge are exactly its old common neighbors, and increments to old edges are independent except for shared resource edges.

This gives a completely explicit *minimum-conflict matching compiler* for fixed π:
1. Discard candidates whose old codegree exceeds 2. Every remaining candidate with old codegree1 has no external page and is always usable. Its internal old edge resources x_i-p_ij and x_i-y_{π(j)} are globally distinct across candidates.
2. Each candidate with codegree2 has exactly ONE external page w outside B∪W (w may belong to P or be any outside vertex). Its two additional OLD edge resources are {w,p_ij} and {w,y_{π(j)}}. Neither is any candidate's internal resource: w cannot be in B since p_ij has exactly one B-neighbor, and w cannot be in W since W is independent.
3. Build a bipartite graph whose left vertices are the distinct resource edges touching W, and whose right vertices are the distinct resource edges not touching W. Each two-page candidate gives an edge between its two resources. The two-resource types are disjoint even when w is another grid page.

Then the maximum legal simultaneous additions is EXACTLY
    # one-page candidates + maximum matching size of this resource graph.
Necessity: a shared old edge would gain two pages in a cap-one host. Sufficiency: matched resource edges and the unique internal ones account for every possible new triangle, and no two-new-edge triangle exists. Every existing edge remains supported and every new edge has one or two pages. Thus this is a same-order certificate without any retired vertices, on arbitrary ambient geometry; the only restriction is the chosen derangement grid alphabet.

The open issue is NOT just how many cells have a geometric neighbor. The bounded-gap moderate-nonedge cover can force almost all these candidate codegrees to be ≥3, so the add-only alphabet may be empty. Then the right problem is costed removal of precisely the excess external pages and preservation of their old private triangles. The matching compiler gives a concrete target after those costs are paid. The isolated gain does not assert a gain inside an arbitrary extremizer.

## Replays

Exact construction of M_2 on all s,t=3..31 up to transposition (435 parameter pairs, 33,253 pages in total), checking every cell multiplicity and page size. The saved code emits actual labelled rectangles.
```js
function rectangle(s,t,b=2){if(s>t)return rectangle(t,s,b);if(b!==2)throw Error("only cap2");let P=[];
function append(a,B){P.push({a,b:B})}
if(s%2===0||t%2===0){for(let i=0;i<s;i+=2)for(let j=0;j<t;j+=2)append([i,...(i+1<s?[i+1]:[])],[j,...(j+1<t?[j+1]:[])])}
else{
 let r=s%4===3?s:s-2,C=[];let cover=n=>{let c=[];for(let i=0;i<n-1;i+=2)c.push([i,i+1]);c.push([0,n-1]);return c};
 let base=cover(r);
 for(let j=0;j<r;j++){let a=base.map(pair=>pair.map(x=>(x+j)%r).sort((x,y)=>x-y));if(r<s)a.push([r,r+1]);C.push(a)}
 while(C.length<t)C.push(cover(s),cover(s));
 let groups=new Map;for(let j=0;j<t;j++)for(let a of C[j]){let k=a.join(","),l=groups.get(k)||[];l.push(j);groups.set(k,l)}for(let [k,l] of groups)for(let j=0;j<l.length;j+=2)append(k.split(",").map(Number),l.slice(j,j+2))
}
let M=Math.max(Math.ceil(s*Math.ceil(t/2)/2),Math.ceil(t*Math.ceil(s/2)/2));if(P.length!==M)throw Error(["size",s,t,P.length,M]);
let A=new Uint8Array(s*t);for(let z of P){if(z.a.length>2||z.b.length>2)throw Error("cap");for(let i of z.a)for(let j of z.b)A[i*t+j]++}
if(A.some(x=>x<1||x>2))throw Error(["book",s,t]);return {s,t,M,multiplicity:[...A].reduce((m,x)=>(m[x]++,m),[0,0,0]),P}
}
for(let s=3;s<=31;s++) for(let t=s;t<=31;t++) rectangle(s,t);
```
Example square results and explicit page rectangles:
```json
[
 {
  "s": 3,
  "t": 3,
  "M": 3,
  "mul": [
   0,
   6,
   3
  ],
  "P": [
   {
    "a": [
     0,
     1
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     0,
     2
    ],
    "b": [
     0,
     2
    ]
   },
   {
    "a": [
     1,
     2
    ],
    "b": [
     1,
     2
    ]
   }
  ]
 },
 {
  "s": 4,
  "t": 4,
  "M": 4,
  "mul": [
   0,
   16,
   0
  ],
  "P": [
   {
    "a": [
     0,
     1
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     0,
     1
    ],
    "b": [
     2,
     3
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     2,
     3
    ]
   }
  ]
 },
 {
  "s": 5,
  "t": 5,
  "M": 8,
  "mul": [
   0,
   20,
   5
  ],
  "P": [
   {
    "a": [
     0,
     1
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     0,
     1
    ],
    "b": [
     3,
     4
    ]
   },
   {
    "a": [
     0,
     2
    ],
    "b": [
     0,
     2
    ]
   },
   {
    "a": [
     3,
     4
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     3,
     4
    ],
    "b": [
     2
    ]
   },
   {
    "a": [
     1,
     2
    ],
    "b": [
     1,
     2
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     3,
     4
    ]
   },
   {
    "a": [
     0,
     4
    ],
    "b": [
     3,
     4
    ]
   }
  ]
 },
 {
  "s": 6,
  "t": 6,
  "M": 9,
  "mul": [
   0,
   36,
   0
  ],
  "P": [
   {
    "a": [
     0,
     1
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     0,
     1
    ],
    "b": [
     2,
     3
    ]
   },
   {
    "a": [
     0,
     1
    ],
    "b": [
     4,
     5
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     2,
     3
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     4,
     5
    ]
   },
   {
    "a": [
     4,
     5
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     4,
     5
    ],
    "b": [
     2,
     3
    ]
   },
   {
    "a": [
     4,
     5
    ],
    "b": [
     4,
     5
    ]
   }
  ]
 },
 {
  "s": 7,
  "t": 7,
  "M": 14,
  "mul": [
   0,
   42,
   7
  ],
  "P": [
   {
    "a": [
     0,
     1
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     0,
     1
    ],
    "b": [
     3,
     5
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     0,
     2
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     3,
     5
    ]
   },
   {
    "a": [
     4,
     5
    ],
    "b": [
     0,
     2
    ]
   },
   {
    "a": [
     4,
     5
    ],
    "b": [
     4,
     5
    ]
   },
   {
    "a": [
     0,
     6
    ],
    "b": [
     0,
     2
    ]
   },
   {
    "a": [
     0,
     6
    ],
    "b": [
     4,
     6
    ]
   },
   {
    "a": [
     1,
     2
    ],
    "b": [
     1,
     2
    ]
   },
   {
    "a": [
     1,
     2
    ],
    "b": [
     4,
     6
    ]
   },
   {
    "a": [
     3,
     4
    ],
    "b": [
     1,
     3
    ]
   },
   {
    "a": [
     3,
     4
    ],
    "b": [
     4,
     6
    ]
   },
   {
    "a": [
     5,
     6
    ],
    "b": [
     1,
     3
    ]
   },
   {
    "a": [
     5,
     6
    ],
    "b": [
     5,
     6
    ]
   }
  ]
 },
 {
  "s": 8,
  "t": 8,
  "M": 16,
  "mul": [
   0,
   64,
   0
  ],
  "P": [
   {
    "a": [
     0,
     1
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     0,
     1
    ],
    "b": [
     2,
     3
    ]
   },
   {
    "a": [
     0,
     1
    ],
    "b": [
     4,
     5
    ]
   },
   {
    "a": [
     0,
     1
    ],
    "b": [
     6,
     7
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     2,
     3
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     4,
     5
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     6,
     7
    ]
   },
   {
    "a": [
     4,
     5
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     4,
     5
    ],
    "b": [
     2,
     3
    ]
   },
   {
    "a": [
     4,
     5
    ],
    "b": [
     4,
     5
    ]
   },
   {
    "a": [
     4,
     5
    ],
    "b": [
     6,
     7
    ]
   },
   {
    "a": [
     6,
     7
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     6,
     7
    ],
    "b": [
     2,
     3
    ]
   },
   {
    "a": [
     6,
     7
    ],
    "b": [
     4,
     5
    ]
   },
   {
    "a": [
     6,
     7
    ],
    "b": [
     6,
     7
    ]
   }
  ]
 },
 {
  "s": 9,
  "t": 9,
  "M": 23,
  "mul": [
   0,
   72,
   9
  ],
  "P": [
   {
    "a": [
     0,
     1
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     0,
     1
    ],
    "b": [
     3,
     5
    ]
   },
   {
    "a": [
     0,
     1
    ],
    "b": [
     7,
     8
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     0,
     2
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     3,
     5
    ]
   },
   {
    "a": [
     2,
     3
    ],
    "b": [
     7,
     8
    ]
   },
   {
    "a": [
     4,
     5
    ],
    "b": [
     0,
     2
    ]
   },
   {
    "a": [
     4,
     5
    ],
    "b": [
     4,
     5
    ]
   },
   {
    "a": [
     4,
     5
    ],
    "b": [
     7,
     8
    ]
   },
   {
    "a": [
     0,
     6
    ],
    "b": [
     0,
     2
    ]
   },
   {
    "a": [
     0,
     6
    ],
    "b": [
     4,
     6
    ]
   },
   {
    "a": [
     7,
     8
    ],
    "b": [
     0,
     1
    ]
   },
   {
    "a": [
     7,
     8
    ],
    "b": [
     2,
     3
    ]
   },
   {
    "a": [
     7,
     8
    ],
    "b": [
     4,
     5
    ]
   },
   {
    "a": [
     7,
     8
    ],
    "b": [
     6
    ]
   },
   {
    "a": [
     1,
     2
    ],
    "b": [
     1,
     2
    ]
   },
   {
    "a": [
     1,
     2
    ],
    "b": [
     4,
     6
    ]
   },
   {
    "a": [
     3,
     4
    ],
    "b": [
     1,
     3
    ]
   },
   {
    "a": [
     3,
     4
    ],
    "b": [
     4,
     6
    ]
   },
   {
    "a": [
     5,
     6
    ],
    "b": [
     1,
     3
    ]
   },
   {
    "a": [
     5,
     6
    ],
    "b": [
     5,
     6
    ]
   },
   {
    "a": [
     6,
     7
    ],
    "b": [
     7,
     8
    ]
   },
   {
    "a": [
     0,
     8
    ],
    "b": [
     7,
     8
    ]
   }
  ]
 }
]
```

## Archive bridges

- [Masked multiplication tensor and biclique components](https://github.com/eliottcassidy2000/math/blob/037572256010ca52de613969235a0eb5049f2408/research/masked_multiplication_tensor_biclique_slices_and_score_blindness_20261213.md): actual rectangular support, not just matrix rank. Here a physical page is exactly a small rectangle, and overlapping pages require an explicit multiplicity check.
- [Erdős 151 marked port capacity](https://github.com/eliottcassidy2000/math/blob/037572256010ca52de613969235a0eb5049f2408/05-knowledge/results/kaczynski_erdos151_collision_port_capacity_matching_rigidity_20261212.md): shared-neighbor collisions become a matching/cut budget. Here the two external old edges are literal matching resources.
- [Chan–Pak two-contact planar fold](https://github.com/eliottcassidy2000/math/blob/037572256010ca52de613969235a0eb5049f2408/05-knowledge/results/chanpak_hadwiger_planar_folds_20261122/CONTACT-FOLDS.md): expected contact algebra and actual simultaneous contacts are different. Here a new edge with one true page is free of extra conflicts, while two true pages expose a named external resource.

The next target is to combine this rectangle matching compiler with the existing costed petal removals in the genuinely high-codegree case. The proof here leaves all unmodeled outside edges intact and makes their obstruction explicit.
