# A closed longest-cycle distribution for the two independently marked Ferrers cuts

The [two-cut theorem](https://github.com/eliottcassidy2000/math/blob/5da6241908ca5795fb7f358527710a06503867ad/research/hardy-pollock-singleton-third-factor-two-independent-ferrers-cuts.md) counts all four-slot-safe ways to attach one sentinel to a fixed bipartite Ferrers orientation. The [singleton clock](https://github.com/eliottcassidy2000/math/blob/90fdd6b81c5935a65ecc9837ee52bccb3ee467ee/research/weil-pollock-singleton-ferrers-clock-and-seven-trade-census.md) reads the longest simple cycle from that attachment. The [marked cycle enumerator](https://github.com/eliottcassidy2000/math/blob/e51f7e7214fe2f527d2c5c776ef5336c6c734192/research/pollock-seven-slot-seams-and-sentinel-cycle-enumerator.md) counts cycles within one orientation and gives a longest-cycle distribution when all edges go from the sentinel into one shore and back from the other. Here we count orientations by their longest cycle with **neither side of the sentinel fixed**.

## Endpoints, not witnesses

Write the old graph in alternating maximal source layers L_1,...,L_t. In either color, a safe sentinel attachment has its in-neighbors first and out-neighbors last, with at most one split layer. This is exactly the no-directed-square test. A cyclic safe attachment has a unique forward direction from a sentinel-out layer of one color to a later sentinel-in layer of the other color. There cannot be two forward directions: write o_A,o_B for the first out layers and i_A,i_B for the last in layers (if defined). The safe cuts imply i_A≤o_A and i_B≤o_B, so o_A<i_B and o_B<i_A cannot both hold.

In the forward direction, its earliest out layer L_i and latest in layer L_j specify the maximum perfectly: it is j−i+2. Conversely, choose any i<j of opposite colors. A nonempty subset of L_i is marked out and a nonempty subset of L_j is marked in; all other vertices' directions are forced by the same-color cuts. Thus, for the fixed old graph, the exact count at longest length 2r+1 is
```text
sum over j−i=2r−1 of (2^|L_i|−1)(2^|L_j|−1).
```
This is a count of banks, *not* of witnesses in a bank. The two marks are unique even when several cycles reach the same maximum.

## Labeled EGF

Let A=e^x−1, B=e^y−1 be nonempty ordinary blocks of the two colors. A block with a nonempty marked subset has weight X=e^(2x)−e^x, or Y=e^(2y)−e^y. For a first marked A block and last marked B block, the prefix is empty or ends B, giving (1+B)/(1−AB), and the suffix is empty or begins A, giving (1+A)/(1−AB). The interior consists of r−1 pairs B,A. The opposite marked colors give the same product. So the exponential generating function for longest simple cycle exactly 2r+1 is
```text
G_r(x,y) = 2 X Y (1+A)(1+B) (AB)^(r−1) / (1−AB)^2,  r≥1.
```
Equivalently sum u^r G_r by replacing (AB)^(r−1) with u/(1−uAB). The acyclic contribution (including empty shores) is the three-color acyclic ordered layer count with the sentinel taken exactly once: [(1+A)(1+B)/(1−AB)]². Indeed the singleton sentinel forms its own block and the portions before and after it are independent alternating two-color words. Summing the cyclic coefficients recovers the independent-cut total. For m,m old vertices the number with maximum 2m+1 is 2(m!)². For m≥2 the count at the next maximum 2m−1 is 2(m!)²[((m+3)/2)²+2], by expanding one relative degree on each side. Both are counts on labeled shores before choice of axis signs.

```text
old sizes   acyclic    max 3    max 5    max 7    max 9    max 11
(3,3)          1902     2234      792       72
(4,4)         76110   103794    55880    16416     1152
(5,5)       4553166  6750842  4397400  2133000   518400     28800
```

Replay directly by choosing labeled layers, independently of formal series:
```js

function dist(a,b){
 const h=Array(Math.min(a,b)+1).fill(0);
 function C(n,k){let v=1;for(let j=1;j<=k;j++)v=v*(n-j+1)/j;return v}
 function go(x,y,side,ways,L){
  if(x===0&&y===0){
   let ac=1;
   for(const l of L)ac+=2**l-1;
   h[0]+=ways*ac;
   for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j+=2)
    h[(j-i+1)/2]+=ways*(2**L[i]-1)*(2**L[j]-1);
   return;
  }
  const n=side===0?x:y;
  for(let k=1;k<=n;k++)go(x-(side===0?k:0),y-(side===1?k:0),1-side,ways*C(n,k),[...L,k]);
 }
 go(a,b,0,1,[]);go(a,b,1,1,[]);return h;
}

for(const [a,b] of [[3,3],[4,4],[5,5]])console.log(a,b,dist(a,b));
```

Three cross-checks from the archives: [two-factor signed Ferrers ownership](https://github.com/eliottcassidy2000/math/blob/eb9695ce7a61099dfc1a9e7c055d1b3cf7d9d8af/research/pollock-zero-target-half-density-ferrers-crt-classification.md) supplies the alternating source layers but has no cyclic maximum by itself. [The Collatz overlap distinction](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md) cautions against treating an available marked overlap as a unique route: here unique marked endpoint layers do not imply a unique maximizing cycle. [The planar Jacobian dephasing atlas](https://github.com/eliottcassidy2000/math/blob/d317142c6a492f6df33978f151eec2b5e9c52683/07-reflections/planar-jacobian-dephasing-gain-square-row-counterexample-atlas-codex-20260818.md) likewise distinguishes the support of a matching from its term count and gain data; this is an observer comparison, not a Jacobian reduction. These counts concern the majority model and balanced trades and do not certify positive-index Pollock representations or arbitrary odd-length moment sums.
