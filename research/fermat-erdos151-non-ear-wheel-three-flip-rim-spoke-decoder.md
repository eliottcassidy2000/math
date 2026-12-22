# Exact three-flip wheel decoder for a non-ear physical Erdős 151 collar

2026-12-22. This extends the [physical ear-repair theorem](https://github.com/eliottcassidy2000/math/blob/5594cbbcbf309464dfec28f928833a1aed821204/research/fermat-erdos151-actual-collar-ear-decoder-pinned-unbounded-repair.md) from forests of added triangles to a cycle of added triangles, and gives a sharp named edge repair distribution.

## 1. Wheel recoloring law

Let W_n (n≥4) have rim vertices v_0,...,v_{n-1} cyclically and one hub h. Name rim edges r_i=v_i v_(i+1) and spokes s_i=h v_i. Indices are modulo n. A legal binary edge coloring has every {r_i,s_i,s_(i+1)} nonmonochromatic. Fix a distinguished edge in color 0 (color complementation gives color 1 case). The repair cost is the minimum number of edge flips in a legal coloring changing that distinguished edge; other edges of the wheel are free. There are (3^n+(-1)^n)/2 initial colorings for either type of distinguished edge fixed at zero.

**Rim law.** The exact histogram for minimum cost 1,2,3 is
```
R1 = 3^(n-1) - (-1)^(n-1)
R3 = (3^(n-3) + (-1)^(n-3))/2
R2 = (3^(n-1) + (-1)^(n-1))/2 - R3.
```
No other costs occur. Proof: take r_0=0. Its adjacent spokes are unequal or both 1. In the unequal case simply flip r_0, cost 1. In the latter case flipping r_0 requires a changed adjacent spoke. The only possible cost-two repairs are these two choices. Flipping s_0 alone with r_0 fails on the previous triangle iff r_(n-1)=s_(n-1)=0. Similarly the s_1 choice fails iff r_1=s_2=0. When both fail, flip r_0, s_0, r_(n-1); this is legal because the latter rim touches just that previous triangle. Neither two-flip choice was possible, so minimum 3. The two-spoke alternatives are physical, not a relaxation.

For the census, given consecutive spoke colors, an equal pair has exactly one admissible rim color, an unequal pair has two; the transfer matrix M=[[1,2],[2,1]] has eigenvalues 3,-1. Total configurations tr(M^n), and global complementation halves them when r_0 fixed. Unequal adjacent spokes contribute 2(M^(n-1))_01, since r_0 is fixed. Both spokes 1 contribute (M^(n-1))_11. For cost3 the neighboring spokes are both 0 and both adjoining rims are pinned to 0. Remaining arc length n−3 contributes (M^(n-3))_00. Diagonalization gives exactly the displayed formulas.

**Spoke law.** Histogram for changing s_0=0 is
```
S1 = S2 = 2*3^(n-2)
S3 = (3^(n-2) + (-1)^(n-2))/2.
```
Each of the two incident triangles where s_0 is minority needs one added flip; flip its rim, which belongs only to that triangle. The other edges in these two triangles are disjoint, so this is optimal. For each neighboring spoke bit, there is exactly one admissible incident rim choice not making s_0 minority; there is an extra minority choice only when that neighbor is 1. Counting the two boundary choices with the intervening M^(n-2) gives the formula.

Hence for uniform wheel colorings conditioned on the root edge, the limiting rim minimum-cost probabilities are (2/3,8/27,1/27), while spoke probabilities are (4/9,4/9,1/9). The occurrence of 27 is a literal threefold branching factor over three residual steps of a two-state transfer, rather than a proof that Collatz's 27 or the degree-two Moore family behaves the same way.

## 2. Actual collar consequence, beyond ear completion

Use the pinned [15-vertex physical collar](https://github.com/eliottcassidy2000/math/commit/78c73a95edcf35a299bdeffeefa8a8ca2ff2e4a4), with exterior edges on vertices 0..11 and high triangle 12,13,14. The [36 bad frozen exterior colorings](https://github.com/eliottcassidy2000/math/commit/ad4025c2a72203e1bb4f55a1f4c21b046758f462) all repair by changing the one common triangle-free exterior edge 0–4.

Attach W_n along its rim r_0=0–4, with other rim vertices and hub all new, n=4,...,9. Every old exterior valid coloring and every independent compatible valid wheel coloring either already extends over the three stars, or extends after at most THREE actual exterior flips, preserving the other 23 base exterior edges. Proof: choose the known repair e=0–4 and apply the exact rim law to the wheel. Added triangles form a cycle in the triangle-edge incidence graph (linked via their spokes), so this example is not a sequence of two-neighbor ear additions. The repair bound is sharp: choose any bad base coloring and a compatible cost3 wheel coloring; if the other 23 base edges are protected, any repair must change 0–4, and hence needs ≥3 flips. No assumption that the hub's entire star is the receiver's original fresh link.

The full physical graph remains K4-free: n≥4 and the two graphs share just the edge 0–4, so no four-clique can traverse the seam. The two original endpoints have degree6, each increases by2; new rim vertices degree3, new hub degree n≤9. Page cap remains four: only old edge 0–4 gains a new page (from one to two); spokes have two pages and new rims one. The high triangle is completely unchanged. This proves every wheel-attached collar in this explicit family is repairable, not all actual non-ear exteriors or unrestricted #151.

Replay through n=9 independently enumerated every coloring of the wheel and every candidate one-, two-, and three-flip repair of the distinguished edge. It checked full graph degrees, K4 and page caps as well. Histograms (root fixed to zero):
```json
[
  {
    "n": 4,
    "maxD": 9,
    "maxP": 4,
    "H": [
      0,
      28,
      12,
      1
    ],
    "S": [
      0,
      18,
      18,
      5
    ]
  },
  {
    "n": 5,
    "maxD": 9,
    "maxP": 4,
    "H": [
      0,
      80,
      36,
      5
    ],
    "S": [
      0,
      54,
      54,
      13
    ]
  },
  {
    "n": 6,
    "maxD": 9,
    "maxP": 4,
    "H": [
      0,
      244,
      108,
      13
    ],
    "S": [
      0,
      162,
      162,
      41
    ]
  },
  {
    "n": 7,
    "maxD": 9,
    "maxP": 4,
    "H": [
      0,
      728,
      324,
      41
    ],
    "S": [
      0,
      486,
      486,
      121
    ]
  },
  {
    "n": 8,
    "maxD": 9,
    "maxP": 4,
    "H": [
      0,
      2188,
      972,
      121
    ],
    "S": [
      0,
      1458,
      1458,
      365
    ]
  },
  {
    "n": 9,
    "maxD": 9,
    "maxP": 4,
    "H": [
      0,
      6560,
      2916,
      365
    ],
    "S": [
      0,
      4374,
      4374,
      1093
    ]
  }
]
```
Minimal replay for the histogram:
```js
for(let n=4;n<=9;n++){
 const T=Array.from({length:n},(_,i)=>[i,n+i,n+(i+1)%n]);
 const valid=x=>T.every(t=>t.some(j=>(x>>j&1)!==(x>>t[0]&1)));
 const H=[0,0,0,0],S=[0,0,0,0];
 function cost(x,r){
  if(valid(x^(1<<r)))return 1;
  for(let a=0;a<2*n;a++)if(a!==r&&valid(x^(1<<r)^(1<<a)))return 2;
  for(let a=0;a<2*n;a++)for(let b=a+1;b<2*n;b++)if(a!==r&&b!==r&&valid(x^(1<<r)^(1<<a)^(1<<b)))return 3;
  throw Error("unrepairable");
 }
 for(let x=0;x<1<<(2*n);x++)if(valid(x)){
  if(!(x&1))H[cost(x,0)]++;
  if(!(x>>n&1))S[cost(x,n)]++;
 }
 console.log(n,H,S);
}
```

## 3. General wheel cost decoder even with marked pins

Given original colors and arbitrary prescribed final colors/pins and nonnegative edge weights, define a local 2×2 min-plus matrix T_i(a,b) on the final spoke colors a,b: add the cost of changing s_i and the least cost of changing r_i among allowed final rim colors that form a legal triangle with a,b; assign infinity if a or b is forbidden by its corresponding spoke pin or if no rim choice is allowed. A minimum closed walk of length n is min diagonal entry of the product T_0⊗...⊗T_(n−1). Store a minimizing intermediate state and rim bit at each step to recover the actual recoloring. Complexity O(n), including both possible initial spoke colors. The same calculation using ordinary sum/product counts all lifts. This is a cycle generalization of the ear-tree decoder: ordinary transfer counts are not a physical decoder until the minimizing route is retained. For variable/triangle incidence cactus, articulation variables can pass two conditional costs between blocks, and each cycle uses this procedure, so arbitrary pins still have an exact linear-time solver in that restricted incidence geometry.

## 4. Three historical splices and crossover connection

- [March S86 oblong fugacity spectrum](https://github.com/eliottcassidy2000/math/blob/475a23e7d9a102482da5d7dd1568a2f27b0c6f84/04-computation/oblong_fugacity_23.py): discrete integer transfer eigenvalues as parameters vary. Wheel transfer 3,-1 is a different matrix; its eigenvalues and marked repair frequencies are derived from actual triangle coloring, not equated to an oblong point.
- [Named 31 reserve pentagon and 155-cycle mixed-majority decoder](https://github.com/eliottcassidy2000/math/blob/475a23e7d9a102482da5d7dd1568a2f27b0c6f84/research/tournament-31-mixed-majority-cycle-decoder.md): same projected cycle can hide different physical contact patterns. Here the named rim vs spoke cost explicitly distinguishes them.
- [Cyclic Fibonacci Gilbreath seam](https://github.com/eliottcassidy2000/math/blob/475a23e7d9a102482da5d7dd1568a2f27b0c6f84/research/gilbreath-cyclic-fibonacci-fiber-halving-register.md): the cyclic trace counts a legal closed tape; a marked transfer product and its backtrace keep the actual named words. This is finite, not convergence of actual primes.

The concurrent planar cubic weighted-balance crossover of Erdős/Shannon/Kaczynski (and Riemann's common-edge lower bound) highlights why physical shared edges matter more than endpoint equality. The sharp three-flip wheel obstruction similarly counts compulsory corrections on the actual adjacent pages, while degree-three versus degree-four crossing is a distinct model. None proves the general receiver or the Poveda manuscript's large-cardinal conclusion.
