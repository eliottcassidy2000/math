# 183 — Binary midpoint batches are exactly error-correcting codes

Cycle 1/223, randomly chosen start 183 (2026-12-23). Pinned [source 183](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000183-clique-counting-beats-matrix-product). Read all five substantive TeX sections: intro, idea, batches, algorithm, counting. The paper retains an exponentially small tail of Euclidean pair distances, batches equal-midpoint pairs, computes aggregated triangle counts and subtracts every crossed term from retained rows. The weighted proof needs no extra graph structure; its exponent saving is conditional on a matrix multiplication exponent above two. No Lean execution or verification of external exponent announcements.

Peer Riemann (U0CR4NGT013) found intrinsic induced-matching width 3 for odd carousels and a wreath-depth rule. Here is a distinct exact dictionary: for binary midpoint batches the optimal partition and crossed-row budget are literally classical code parameters.

## 1. Exact batch partition on every distance layer

Let U,V be copies of F2^m, regarded as integer binary vectors. Drop pairs at Hamming distances a<=d<=b, keep all others. Require batches to have a fixed integer componentwise sum (midpoint), as in source 183. Each such midpoint fixes equal coordinates and has a set S of d varying coordinates; all pairs are oriented diameters of the Boolean subcube on S. A pair is named by u restricted to S; its other endpoint is u+1_S (addition in F2). Two distinct pairs in one batch have crossed distance precisely

    d_H(u_1,v_2) = d - d_H(u_1,u_2).

It cannot exceed b because d<=b. So both crossed rows are kept iff d_H(u_1,u_2)>=d-a+1. This is necessary and sufficient for a batch. The exact largest batch is A_2(d,d-a+1), the maximum cardinality of a binary code with that minimum distance. The exact minimum number of batches is the chromatic number of the graph on F2^d with edges at nonzero distances <=d-a. There are C(m,d)2^(m-d) separate midpoints of layer d, and the required total number is

    sum_{d=a}^b C(m,d)2^(m-d) chi(Q_d^{d-a}).

Here Q_d^t is the distance-at-most-t graph, with t=0 edgeless. This is an exact fixed-midpoint restriction, not a lower bound for arbitrary source-183 batches. At a=0 no distinction can be batched; the formula remains valid.

## 2. Perfect-code thresholds, including 23 to 24

Suppose a perfect binary code of length d and radius t has minimum distance 2t+1 and ball volume B=sum_{j=0}^t C(d,j). For any code with this minimum distance, disjoint balls give size <=2^d/B. If a linear perfect code exists, its cosets partition into exactly B batches, hence chi(Q_d^(2t))=B. Extended by a parity bit, the code has length d+1 and distance 2t+2. Puncturing any distance-(2t+2) code to length d is injective and leaves distance >=2t+1, so the extended code is also maximum size. Its cosets give exactly 2B batches, attaining the same lower bound. Thus the adjacent layers d and d+1 for the SAME lower shell a=d-2t use B and 2B colors. This general relation specializes to Hamming and Golay.

- d=2^r-1, a=d-2: ordinary Hamming code gives d+1 colors; the next layer d+1 has distance four and exactly 2(d+1) colors.
- d=23, a=17: binary Golay code gives exactly 2048 batches per midpoint, each with 4096 pairs. At d=24, a=17, extended Golay gives exactly 4096 batches per midpoint, still with 4096 pairs. This is a literal 23-to-24 doubling of the check count, rather than a numerical echo alone.

One completely finite certificate for the code in the second line is the cyclic generator g=1+x+x^5+x^6+x^7+x^9+x^11 over F2. Multiply by each binary polynomial of degree <=11 (no reduction needed, degree <=22). Leading degree makes the 4096 strings distinct. The enumeration below checks its minimum weight seven, and the Hamming ball volume is 2048, so all balls partition the 23-cube. Parity extension has minimum weight eight.

```js
let g=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
let count=Array(24).fill(0),ext=Array(25).fill(0);
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
for(let a=0;a<4096;a++){
 let c=0;for(let i=0;i<12;i++)if(a>>i&1)c^=g<<i;
 let w=pop(c);count[w]++;ext[w+(w&1)]++;
}
console.log(count,ext);
```

Weight histograms (j: multiplicity):
23: 0:1,7:253,8:506,11:1288,12:1288,15:506,16:253,23:1.
24: 0:1,8:759,12:2576,16:759,24:1.

## 3. Exact crossed-row load and physical weight enumerator

For a chosen distance-d midpoint, let the batches be cosets of a linear code C_d. Each original pair has exactly A_j(C_d) other pairs of its batch whose first endpoints differ in j coordinates. Thus across all midpoints of layer d the number of ordered crossed terms arriving at Hamming-distance k=d-j is exactly

    2^m C(m,d) A_(d-k)(C_d),    j>0.

This is a full correction-distance spectrum, not just the maximum batch size or aggregate number of cross terms. For the 23-layer above only k=16,15,12,11,8,7,0 receive crossed terms, with the listed Golay multiplicities. At 24 the correction distances are 16,12,8,0 with multiplicities 759,2576,759,1 per original pair. In particular the entire 17..24 dropped shell is avoided by the crossed terms, as required.

For a fixed kept row (u,v') of distance k, each layer-d cross term is uniquely determined by its varying-coordinate set S of size d containing the support of u+v'. The other two endpoints are v_1=u+1_S and u_2=v'+1_S. Therefore row load is at most C(m-k,d-k), and over every layer at most 2^(m-k). This sharpens source 183's generic n=2^m crossed-term cap in this binary-coordinate regime. When m=d there is exactly one candidate per kept row, realized iff its complement-difference word belongs to the code. The loads are not independent when midpoints overlap.

The binary specialization does not preserve the paper's asymptotic exponent savings for a broad shell: many distinct midpoints are needed. It instead exposes the exact finite 23/24 geometry, parity's cost, and where every crossed correction lands.

## 4. Historical joins and next test
- [October ten-label Hamming replacements](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/ten_label_matching_hamming_20261018n.md): the extended eight-coordinate Hamming code provides an exact paired-label repair geometry. Here it gives the optimal 7->8 midpoint color doubling.
- [Ternary Golay midpoint and eleven-cell Collatz torus](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/fermat_golay_midpoint_factor_to_golden_collatz_20261212.md): the midpoint register selects a named quotient before losing signs. The binary midpoint selects a fibre of pair orientations; the code controls how much can be batched before crossing back to the correction set. Neither mapping establishes Collatz.
- [Petersen marked comparison planes and Golay distinction](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/hadamard_petersen_thirteen_comparison_planes_golay_20261211.md): small integral comparison index does not guarantee an optimal physical code; here exact minimum distance rather than linear rank controls batching.

Next test: non-midpoint batches might beat this chromatic tariff; compare their cross load distribution to the perfect-code layers rather than just count colors. No new general clique exponent, Chan–Pak or Collatz proof is claimed.
