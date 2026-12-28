# Complementary-pair mod-four response is a tetrahedral 2-cycle; exact balanced octahedron selector and Arf-sign counterexamples

The [odd-cycle expansion of the Rédei–Berge symmetric function, Grinberg–Stanley](https://www.cip.ifi.lmu.de/~grinberg/algebra/redeiberge.pdf#page=14) implies q(T)=(H(T)−1)/2 mod2 is parity of the number of directed simple odd cycles. Compare [S13 archive apex conditional residue](https://github.com/eliottcassidy2000/math/commit/b38194c0cfb835dae5b4046217af79981c22fd02) and the newly proved one-apex alternating polar read. This note moves from a single freely attached apex to the actual complementary two-newcomer operation used in the nested regular ladder. No Chan–Pak or absolute gap-two claim.

## 1. The degree-three response and literal tetrahedra

Given any old tournament T on n sites, attach x,y with arc x→y. Put Boolean a_i=1[x→i] and complementary contact 1[y→i]=1−a_i. The integer polynomial H is not being approximated: its mod-four read q(a)=(H(child)−1)/2 mod2 is a multilinear Boolean polynomial of degree <=3. For a regular odd parent and |a|=(n−1)/2 this produces exactly the regular complementary child.

Proof by the odd-cycle parity expansion. Cycles not using the new sites contribute a constant. Cycles using exactly one of x,y come from directed old paths i→...→j of even vertex count. Sum of the two possible assignments gives a_i(1+a_j)+(1+a_i)a_j=a_i+a_j. Cycles using both new sites consecutively use the arc x→y, and old paths of odd vertex count contribute (1+a_i)(1+a_j), with repeated endpoints reduced Booleanly. These terms are at most quadratic.

A cycle with nonconsecutive x,y splits into two nonempty disjoint directed old paths P,Q, with combined old vertex count odd. Pair their two orders, since each ordered choice is one candidate cycle rooted at x. For endpoint monomials X_P (product of distinct endpoint bits) and Y_P (product of their complements), contribution is X_P Y_Q + Y_P X_Q. If one path is a singleton, its cubic terms cancel. If both have two endpoints i,j and k,l, their quartic term cancels and the cubic part is precisely

a_i a_j a_k + a_i a_j a_l + a_i a_k a_l + a_j a_k a_l.

It is the **boundary of the named tetrahedron {i,j,k,l}**. Thus the cubic coefficient tensor c is a binary simplicial 2-cycle: every pair ij belongs to an even number of its nonzero triangles. More precisely it is the sum of the tetrahedral boundaries over unordered disjoint nontrivial directed path pairs of odd total vertex count. This realizes a literal three-to-four boundary operation, not a numerical analogy.

Independent complement read: a→1+a reverses the newcomer contact roles; swapping newcomer labels restores contacts and reverses only their mutual arc. Cycles whose validity toggles contain that arc in one direction or the other. Paired old paths i→...→j with odd vertex count give (1+a_i)(1+a_j)+a_i a_j=1+a_i+a_j (singleton gives1). The constant counts H(T[S]) over odd |S| and is 2^(n−1)=0 mod2 for n>=2. Hence q(a)+q(1+a) is linear, whose coefficients are the named nonzero even-length simple path endpoint parities. This recovers the pair-incidence cycle condition from the quadratic coefficient of the complement derivative as an independent check.

## 2. Exact criterion for reducing the cubic on balanced slices

Fix weight L with 3<=L<=n−3. Three disjoint exchanges (pairs (a,b),(c,d),(e,f)) with one selected site per pair and L−3 selected outside sites make an eight-corner cube in the balanced slice. Its total XOR of q values is the pairing of c with the octahedron boundary consisting of its eight triples (one from each pair). Thus when nonzero, the eight cuts realize both Hamilton residues, independently of the outside contacts; at worst one of the eight is the rarer residue. This is a six-contact selector, not a statement about absolute H differences.

There is a complete small test bank. In the complete (n−1)-simplex over F2, let Z_2 be the space of triangle 2-cycles (pair incidences even), and let d(c) be the vector of vertex-incidence parities of its faces. Then the subspace O spanned by all octahedral boundaries is exactly ker(d:Z_2→F2^n), and

dim O = binom(n−1,3)−(n−1), n>=6.

In fact octahedra containing one fixed root pair already span it. Proof: root r, and write the standard basis of Z_2 as tetrahedron boundaries b_{abc}=∂{r,a,b,c} for distinct nonroot sites. This is a basis by the usual cone identity (subtract all nonroot triangles; remaining 2-cycle with every triangle containing r is zero by its nonroot pair incidences). Vertex degrees send b_{abc} to e_r+e_a+e_b+e_c, spanning the even-weight subspace of dimension n−1 (differences of two four-sets sharing three vertices give every pair). Each octahedron has even vertex degrees, so O⊂ker d.

To prove reverse equality, test any linear functional λ on this basis annihilating octahedra with root r paired to a. The other pairs (b,c),(d,e) give
λ_{abd}+λ_{abe}+λ_{acd}+λ_{ace}=0
for any five distinct nonroot sites. For fixed a the symmetric pair function λ_{a,*,*} has zero four-cycle sums. Thus all triangle sums of that pair function are one constant C_a, since two triangles sharing an edge differ by a four-cycle and such triangles form a connected overlap graph. For distinct a,b,c,d this yields C_a+C_b=λ_{acd}+λ_{bcd}. Hence K_{cd}=λ_{acd}+C_a is independent of a. By symmetry K_{cd}=C_c+L_d, and L_d+C_d is one common constant K. Therefore λ_{abc}=C_a+C_b+C_c+K. Its own defining triangle sums force K=0. The annihilator has dimension n−1 and is exactly the dual of d. This proves the rank formula and the root-anchored spanning claim.

For any cubic coefficient tensor c (the pair-response tensors are in Z_2), define its rooted read λ_{abc}=<c,b_{abc}>=c_{abc}+c_{rab}+c_{rac}+c_{rbc}. Then the following are equivalent:
(i) all balanced three-exchange cubes have zero third derivative;
(ii) only the rooted octahedral tests vanish;
(iii) λ_{abc}=g_a+g_b+g_c for some vertex register g;
(iv) q restricted to weight L can be represented by a quadratic Boolean polynomial.
The first three follow by span and functional classification, and a quadratic on any exchange cube has zero third derivative. To see sufficiency, P(a)=Σ_{i<j, i,j≠r} c_{rij} a_i a_j. The c_{rij} terms in the entire cubic equal (Σ a)P(a) (the two repeated quadratic contributions cancel). The remaining λ terms equal Σ_i g_i a_i Σ_{j<k, j,k≠r,i}a_j a_k. With |a|=L and a_i=1, the inner sum is binom(L−a_r−1,2) mod2, an affine function of the single bit a_r. The entire cubic therefore reduces to degree<=2 on the slice. This is an exact diagnostic for whether the complementary-cut mod4 read admits a quadratic reduction, not a claim that it always does.

For Paley7 (arcs residues 1,2,4), the full complementary q is the sum of its fourteen directed cyclic triangle monomials, with no lower terms. Direct replay establishes this specific identity. In the regular cuts of weight3, it is simply the indicator that the selected 3-set cycles. The pairs (1,2),(3,5),(4,6) with vertex0 unselected give cuts 26,28,50,52,74,76,98,100 with q values 1,0,0,1,0,0,1,0: odd total XOR, so this cubic does NOT reduce to a quadratic on balanced cuts. In contrast the regular carousel at odd orders3,5,7 in the direct sample has q identically1. Thus universal one-apex selector results do not automatically transfer to balanced complementary extension; there are actual obstructions and actual cubic selectors.

## 3. Opposite signed one-apex Gauss bias despite identical coarse decks and skew spectrum

Two exact order7 parents (lex upper edge masks, bit1=i→j) are 90926 and848220. Both H=139, score multiset (2,2,3,3,3,4,4). Identical unmarked odd-cycle packing polynomial is x^7+12x^4 y+25x²y+12y+10xy². Their signed-skew characteristic polynomial is identically x^7+21x^5+99x³+71x. They share the arc score-contrast histogram, the unmarked rooted triangle histogram, the edge triangle codegree histogram, and Q rank6. Yet exact direct count of all 128 one-apex cuts yields H≡(1,3) mod4 counts (72,56) versus (56,72). Hence the *sign*, and not just magnitude/rank, is lost by all these combined marginal observers. The rooted **joint** (score,triangle count) and edge (tail score,head score,triangle codegree) decks differ, so do not overclaim identical joint decks. Distinct sign also certifies nonisomorphism even up to converse (both preserve all apex Hamilton counts up to relabeling contacts). Exact matrices, invariants and polynomial:
```json
{
  "witnesses": [
    {
      "mask": "90926",
      "A": [
        92,
        49,
        98,
        38,
        12,
        17,
        58
      ],
      "rank": 6,
      "bias": 16,
      "q": {
        "n": 7,
        "Q": [
          88,
          96,
          104,
          69,
          65,
          70,
          63
        ],
        "lin": 11,
        "c": 1
      },
      "char": [
        "1",
        "0",
        "21",
        "0",
        "99",
        "0",
        "71",
        "0"
      ],
      "z": {
        "score": [
          2,
          2,
          3,
          3,
          3,
          4,
          4
        ],
        "odd": [
          0,
          0,
          0,
          12,
          0,
          25,
          0,
          12
        ],
        "p33": 10,
        "signs": [
          -3,
          -2,
          -2,
          -2,
          -2,
          -1,
          -1,
          -1,
          -1,
          -1,
          0,
          0,
          0,
          0,
          0,
          0,
          0,
          0,
          1,
          1,
          1
        ],
        "c_i": [
          4,
          5,
          5,
          5,
          5,
          6,
          6
        ],
        "tlist": [
          0,
          0,
          1,
          1,
          1,
          1,
          1,
          2,
          2,
          2,
          2,
          2,
          2,
          2,
          2,
          2,
          2,
          2,
          3,
          3,
          3
        ]
      }
    },
    {
      "mask": "848220",
      "A": [
        56,
        21,
        113,
        22,
        96,
        10,
        43
      ],
      "rank": 6,
      "bias": -16,
      "q": {
        "n": 7,
        "Q": [
          126,
          93,
          19,
          115,
          15,
          73,
          43
        ],
        "lin": 35,
        "c": 1
      },
      "char": [
        "1",
        "0",
        "21",
        "0",
        "99",
        "0",
        "71",
        "0"
      ],
      "z": {
        "score": [
          2,
          2,
          3,
          3,
          3,
          4,
          4
        ],
        "odd": [
          0,
          0,
          0,
          12,
          0,
          25,
          0,
          12
        ],
        "p33": 10,
        "signs": [
          -3,
          -2,
          -2,
          -2,
          -2,
          -1,
          -1,
          -1,
          -1,
          -1,
          0,
          0,
          0,
          0,
          0,
          0,
          0,
          0,
          1,
          1,
          1
        ],
        "c_i": [
          4,
          5,
          5,
          5,
          5,
          6,
          6
        ],
        "tlist": [
          0,
          0,
          1,
          1,
          1,
          1,
          1,
          2,
          2,
          2,
          2,
          2,
          2,
          2,
          2,
          2,
          2,
          2,
          3,
          3,
          3
        ]
      }
    }
  ],
  "replay": [
    {
      "mask": "90926",
      "H": 139,
      "hist": [
        72,
        56
      ],
      "root": [
        [
          2,
          5
        ],
        [
          2,
          5
        ],
        [
          3,
          5
        ],
        [
          3,
          5
        ],
        [
          3,
          6
        ],
        [
          4,
          4
        ],
        [
          4,
          6
        ]
      ],
      "pairs": [
        [
          2,
          2,
          2
        ],
        [
          2,
          3,
          2
        ],
        [
          2,
          3,
          3
        ],
        [
          2,
          4,
          3
        ],
        [
          3,
          2,
          0
        ],
        [
          3,
          2,
          2
        ],
        [
          3,
          2,
          2
        ],
        [
          3,
          2,
          2
        ],
        [
          3,
          3,
          1
        ],
        [
          3,
          3,
          2
        ],
        [
          3,
          3,
          2
        ],
        [
          3,
          4,
          2
        ],
        [
          3,
          4,
          3
        ],
        [
          4,
          2,
          0
        ],
        [
          4,
          2,
          1
        ],
        [
          4,
          2,
          1
        ],
        [
          4,
          3,
          1
        ],
        [
          4,
          3,
          1
        ],
        [
          4,
          3,
          2
        ],
        [
          4,
          3,
          2
        ],
        [
          4,
          4,
          2
        ]
      ]
    },
    {
      "mask": "848220",
      "H": 139,
      "hist": [
        56,
        72
      ],
      "root": [
        [
          2,
          5
        ],
        [
          2,
          5
        ],
        [
          3,
          4
        ],
        [
          3,
          6
        ],
        [
          3,
          6
        ],
        [
          4,
          5
        ],
        [
          4,
          5
        ]
      ],
      "pairs": [
        [
          2,
          2,
          2
        ],
        [
          2,
          3,
          2
        ],
        [
          2,
          3,
          3
        ],
        [
          2,
          4,
          3
        ],
        [
          3,
          2,
          1
        ],
        [
          3,
          2,
          1
        ],
        [
          3,
          2,
          2
        ],
        [
          3,
          2,
          2
        ],
        [
          3,
          3,
          1
        ],
        [
          3,
          3,
          2
        ],
        [
          3,
          3,
          2
        ],
        [
          3,
          4,
          2
        ],
        [
          3,
          4,
          3
        ],
        [
          4,
          2,
          0
        ],
        [
          4,
          2,
          0
        ],
        [
          4,
          2,
          2
        ],
        [
          4,
          3,
          1
        ],
        [
          4,
          3,
          1
        ],
        [
          4,
          3,
          2
        ],
        [
          4,
          3,
          2
        ],
        [
          4,
          4,
          2
        ]
      ]
    }
  ],
  "paley": {
    "n": 7,
    "A": [
      22,
      44,
      88,
      49,
      98,
      69,
      11
    ],
    "triples": [
      [
        0,
        1,
        3
      ],
      [
        0,
        1,
        5
      ],
      [
        0,
        2,
        3
      ],
      [
        0,
        2,
        6
      ],
      [
        0,
        4,
        5
      ],
      [
        0,
        4,
        6
      ],
      [
        1,
        2,
        4
      ],
      [
        1,
        2,
        6
      ],
      [
        1,
        3,
        4
      ],
      [
        1,
        5,
        6
      ],
      [
        2,
        3,
        5
      ],
      [
        2,
        4,
        5
      ],
      [
        3,
        4,
        6
      ],
      [
        3,
        5,
        6
      ]
    ],
    "cubic": 14,
    "witness": {
      "pairs": [
        [
          1,
          2
        ],
        [
          3,
          5
        ],
        [
          4,
          6
        ]
      ],
      "cuts": [
        [
          26,
          1
        ],
        [
          28,
          0
        ],
        [
          50,
          0
        ],
        [
          52,
          1
        ],
        [
          74,
          0
        ],
        [
          76,
          0
        ],
        [
          98,
          1
        ],
        [
          100,
          0
        ]
      ]
    },
    "lin": [
      0,
      0,
      0,
      0,
      0,
      0,
      0
    ]
  }
}
```
Previously on n5, masks8 and10 share H/score/unmarked packing and rank4, but biases8 and0 (different edge/root marginals). At n6 no same coarse score+odd pack+rank pair of distinct bias was found in the complete 32768 labeled census. The order7 strong signed witness is the stronger obstruction; it says nothing about random sign cancellation rates.

## 4. Replays

1524 exhaustive cut evaluations on 21 small old boards n2–8 matched the tetrahedron path-pair cubic and independent complement parity; 252 pair-cycle checks agree. Exact octahedral ranks for all 6-sets and matchings at n6–12 match binom(n−1,3)−(n−1).
```json
{"checks":{"checks":1524,"cycleChecks":252,"results":[{"n":2,"mode":0,"cubic":0,"lin":0},{"n":2,"mode":1,"cubic":0,"lin":0},{"n":2,"mode":2,"cubic":0,"lin":0},{"n":3,"mode":0,"cubic":0,"lin":6},{"n":3,"mode":1,"cubic":0,"lin":5},{"n":3,"mode":2,"cubic":0,"lin":0},{"n":4,"mode":0,"cubic":0,"lin":15},{"n":4,"mode":1,"cubic":0,"lin":15},{"n":4,"mode":2,"cubic":0,"lin":15},{"n":5,"mode":0,"cubic":6,"lin":27},{"n":5,"mode":1,"cubic":6,"lin":27},{"n":5,"mode":2,"cubic":0,"lin":0},{"n":6,"mode":0,"cubic":20,"lin":33},{"n":6,"mode":1,"cubic":20,"lin":51},{"n":6,"mode":2,"cubic":20,"lin":45},{"n":7,"mode":0,"cubic":18,"lin":113},{"n":7,"mode":1,"cubic":26,"lin":99},{"n":7,"mode":2,"cubic":0,"lin":0},{"n":8,"mode":0,"cubic":24,"lin":30},{"n":8,"mode":1,"cubic":32,"lin":195},{"n":8,"mode":2,"cubic":32,"lin":153}]},"octahedralRanks":[{"n":6,"ct":15,"rank":5,"cycleDim":10},{"n":7,"ct":105,"rank":14,"cycleDim":20},{"n":8,"ct":420,"rank":28,"cycleDim":35},{"n":9,"ct":1260,"rank":48,"cycleDim":56},{"n":10,"ct":3150,"rank":75,"cycleDim":84},{"n":11,"ct":6930,"rank":110,"cycleDim":120},{"n":12,"ct":13860,"rank":154,"cycleDim":165}]}
```
```js
function childResidue(A,x){let n=A.length,N=n+2,row=A.slice();row.push(0,0);for(let i=0;i<n;i++)if(x>>i&1){row[n]|=1<<i;row[i]|=1<<(n+1)}else{row[n+1]|=1<<i;row[i]|=1<<n}row[n]|=1<<(n+1);let inM=Array(N).fill(0);for(let i=0;i<N;i++)for(let j=0;j<N;j++)if(row[i]>>j&1)inM[j]|=1<<i;let M=1<<N,dp=new Uint8Array(M*N);for(let i=0;i<N;i++)dp[(1<<i)*N+i]=1;for(let s=1;s<M;s++)for(let t=s;t;t&=t-1){let b=t&-t,v=31-Math.clz32(b),q=s^b;if(!q)continue;let z=0;for(let r=q&inM[v];r;r&=r-1)z+=dp[q*N+31-Math.clz32(r&-r)];dp[s*N+v]=z&3}let h=0;for(let v=0;v<N;v++)h+=dp[(M-1)*N+v];return (h>>1)&1}
function profile(n,mode=0,seed=123456){let S=seed>>>0,rng=()=>{S=(Math.imul(S,1664525)+1013904223)>>>0;return S>>>31},A=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let b=mode===1?1:mode===2?((j-i)<=(n-1)/2?1:0):rng();if(b)A[i]|=1<<j;else A[j]|=1<<i}let f=Uint8Array.from({length:1<<n},(_,x)=>childResidue(A,x)),v=Array.from(f);for(let i=0;i<n;i++)for(let x=0;x<1<<n;x++)if(x>>i&1)f[x]^=f[x^(1<<i)];let hist=Array(n+1).fill(0),terms=[];for(let x=0;x<1<<n;x++)if(f[x]){let c=0;for(let a=x;a;a&=a-1)c++;hist[c]++;if(c>=3)terms.push(x)}return {n,mode,A,hist,terms,counts:[v.filter(x=>!x).length,v.filter(x=>x).length]}}
function cubicFromPaths(A){let n=A.length,M=1<<n,dp=new Uint32Array(M*n),inp=Array(n).fill(0),P=Array.from({length:M},()=>[]),lin=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(A[i]>>j&1)inp[j]|=1<<i;let pc=x=>{let z=0;for(;x;x&=x-1)z++;return z};for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1<<i;for(let s=1;s<M;s++)if(pc(s)>=2){for(let t=s;t;t&=t-1){let b=t&-t,i=31-Math.clz32(b),q=s^b,v=0;for(let a=q&inp[i];a;a&=a-1)v^=dp[q*n+31-Math.clz32(a&-a)];dp[s*n+i]=v}for(let i=0;i<n;i++)if(s>>i&1)for(let j=i+1;j<n;j++)if(s>>j&1)if(((dp[s*n+i]>>j)^(dp[s*n+j]>>i))&1){let e=(1<<i)|(1<<j);P[s].push(e);if(pc(s)%2)lin^=e}}
 let c=new Uint8Array(M);for(let S=1;S<M;S++)if(P[S].length)for(let T=(M-1)^S;T;T=(T-1)&((M-1)^S)){if(T<=S||!P[T].length||(pc(S)+pc(T))%2===0)continue;for(let s of P[S])for(let t of P[T]){let u=s|t;for(let v=u;v;v&=v-1)c[u^(v&-v)]^=1}}return {c,lin}
}
function parentQuad(A){let n=A.length,M=1<<n,inp=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(A[i]>>j&1)inp[j]|=1<<i;let dp=new Uint32Array(n*M),h4=new Uint8Array(n*M),D=Array(n).fill(0);for(let i=0;i<n;i++){dp[(1<<i)*n+i]=1<<i;h4[(1<<i)*n+i]=1}const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};for(let s=1;s<M;s++){let ok=pc(s)%2===0;for(let a=s;a;a&=a-1){let v=a&-a,i=31-Math.clz32(v),q=s^v;if(q){let z=0,c=0;for(let b=q&inp[i];b;b&=b-1){let j=31-Math.clz32(b&-b);z^=dp[q*n+j];c+=h4[q*n+j]}dp[s*n+i]=z;h4[s*n+i]=c&3;if(ok)D[i]^=z}}}let Q=D.map((x,i)=>{let z=x;for(let j=0;j<n;j++)if(D[j]>>i&1)z^=1<<j;return z});let lin=D.reduce((x,y)=>x^y,0),c=0;for(let i=0;i<n;i++)c+=h4[(M-1)*n+i];return {n,Q,lin,c:(c>>1)&1}}
function moduleBoard(m,t,core,contacts){let A=Array(m+t).fill(0);for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)A[i]|=1<<j;let b=0;for(let i=0;i<t;i++)for(let j=i+1;j<t;j++){if(core>>b++&1)A[m+i]|=1<<(m+j);else A[m+j]|=1<<(m+i)}for(let i=0;i<t;i++)for(let j=0;j<m;j++){if(contacts>>i&1)A[m+i]|=1<<j;else A[j]|=1<<(m+i)}return A}
function boundary(q,m,t){let ids=[0,1,m-2,m-1,...Array.from({length:t},(_,i)=>m+i)];return {c:q.c,lin:ids.map(i=>q.lin>>i&1),cross:ids.map(i=>ids.map(j=>q.Q[i]>>j&1))}}
for(let A of [[92,49,98,38,12,17,58],[56,21,113,22,96,10,43]]) {
 let q=parentQuad(A),count=[0,0];
 for(let x=0;x<128;x++){let z=q.c;for(let i=0;i<7;i++)if(x>>i&1){z^=q.lin>>i&1;for(let j=i+1;j<7;j++)if(x>>j&1)z^=q.Q[i]>>j&1}count[z]++} console.log(q,count);
}
console.log(profile(7,2));
```

The user’s triangle/tetrahedron recursion enters literally as the boundary of a four-endpoint path-pair interval. The missing information for Gauss sign is a marked correlation beyond scores, spectra and unmarked odd-cycle packing; for paired balanced extensions it includes the actual tetrahedral boundary read. This differs from [triangular packing second moment and diamond Gram deficit](https://github.com/eliottcassidy2000/math/commit/4b2d23018c450d1f84dabdb30e58603aba9193a0), which controls a separate scalar. It also parallels the older signed path and boundary caches; no proof of ordinary Collatz, unrestricted Hamilton realization or higher odd residue uniformity.
