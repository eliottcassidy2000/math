# Ordinary Rule 30: optimal read banks need not consist of registered pairs

Extension of [Gauss’s two-column theorem](https://github.com/eliottcassidy2000/math/blob/adf05ddbd0814e06dc9a3db82853b2afeb14af30/research/gauss_rule30_bulk_phase_optimal_fault_tolerant_reads_20261213.md). The test concerns the two **pure** unknown-phase carriers, the moving-frame period-eight bulk and the alternating checkerboard. It does not label a wall, the stationary center column, or the Rule 120 reset clock.

Write j for the spatial column, and register the physical time t of a read by i=t+2j modulo 8 (using the convention F²(x)_j=x_(j+1) in the bulk). Every bulk phase is then constant as a function of j at fixed i; every checker phase complements its value when j changes parity. A bank on arbitrarily many columns therefore has counts a_i,b_i on the even and odd columns at each registered time. Put d_i=a_i−b_i, D=Σd_i and N=Σ(a_i+b_i). The worst interclass Hamming distance is exactly
`(N−max_i |−D+2(d_i+d_(i−1))|)/2`.
Indeed first-column bulk XOR checker is a rotation or complement of 126, whose agreement sites form an adjacent circular pair. The signed bias from an even-column read reverses on an odd-column read. This is the same identity as in the two-column proof, with integer multiplicities replacing read indicators.

## The equality cases change at ten reads

Since the two checker phases are complementary, a bank tolerating e arbitrary bit errors needs N≥4e+2. Equality occurs **iff** d_i=c(−1)^i for a single integer c: sum the eight signed biases to get −4D=0, then use the adjacent-sum recurrence. In two columns a nonzero c forces one read at each time (N=8), ruling it out at equality. With more columns this no longer follows. At optimal size 4e+2 the necessary budget for such an unbalanced pattern is 8|c|, so nonzero c first becomes possible at e=2. It is attained with only **three** columns: for each i=0,…,7 take the registered cell at j=i mod 2; at i=0 also take the two cells at j=1 and j=2. The ten cells have d_i=(−1)^i and cross-distance 5; the bank contains just one disjoint complete opposite-parity pair. Thus global cancellation can replace four complete pairs at the exact optimum. With e≤1 paired structure remains forced; with unrestricted columns and physical reads it is always possible to attain the bound, for every e≥0, by using enough registered pairs. Allowable repeated register slots must be distinct physical cells.

**Exact availability count.** If A_i,B_i cells are available in the two parities, the number of optimal N-cell banks is the sum over all integers c of the N-th coefficient in
`prod_i sum_{a−b=c*(−1)^i} binom(A_i,a)binom(B_i,b)z^(a+b)`.
The c branches are disjoint. For prices, replace each binomial choice by the cumulative cost of the cheapest a and b available cells. For fixed c each slot's cheapest state is forced up to adding equal-parity pairs. Its marginal pair costs are nondecreasing (add the next cheapest cell in each parity); choose the required number of least-cost increments across slots. Minimize over c. This gives an exact cheapest-bank algorithm at the information-theoretic minimum size, also detecting infeasibility there. On a bigger bank use the distance condition above without setting the signed biases to zero.

## A readout distinction, not a numerical analogy

The two-column read characterization expresses the rigidity of a small carrier, not the classification of all optimal banks. A cyclic alternating imbalance is invisible to the adjacent-pair observables despite being nonzero. In the [binary cut-matrix archive](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/05-knowledge/results/lagrange_recursive_tournament_operation_triangle_and_four_channel_cut_20261211.md) a checkerboard can similarly be invisible to row/column marginals; that is a point of comparison, not an identification of the two kernels. The [third-tick Fibonacci carrier](https://github.com/eliottcassidy2000/math/blob/bfa242199e354d02612f29d0ba36af5157f79c3f/research/rule30_fibonacci_third_tick_gap_spectrum_20261213.md) has a different assumption and a different alternating exception. The [directed wall calculation](https://github.com/eliottcassidy2000/math/blob/287a33b96860d2db668c069be945417e357f157f/research/gauss_rule30_period8_bulk_walls_and_sheared_recurrence_20261213.md) explains why measuring a bank crossing a wall is outside this theorem. Tested the distance formula on 10,000 six-column banks against all bulk and checker phases and directly tested the ten-cell example.

```js
const rot=(x,r)=>((x>>r)|(x<<(8-r)))&255;
const bit=(x,i)=>(x>>i)&1;
function brute(B){
 let best=Infinity;
 for(let r=0;r<8;r++)for(let phase=0;phase<2;phase++){
  let d=0;
  for(const [i,j] of B)d+=bit(rot(43,r),i)^bit(85,i)^(j&1)^phase;
  best=Math.min(best,d);
 }
 return best;
}
function formula(B){
 const d=Array(8).fill(0);for(const [i,j] of B)d[i]+=j%2?-1:1;
 const D=d.reduce((a,b)=>a+b,0);
 return (B.length-Math.max(...d.map((x,i)=>Math.abs(-D+2*(x+d[(i+7)%8])))))/2;
}
let seed=351777;
const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>29};
for(let h=0;h<10000;h++){
 const B=[];for(let j=0;j<6;j++)for(let i=0;i<8;i++)if(rand()%3===0)B.push([i,j]);
 if(brute(B)!==formula(B))throw Error('formula');
}
const ten=Array.from({length:8},(_,i)=>[i,i&1]).concat([[0,1],[0,2]]);
if(brute(ten)!==5)throw Error('bank');
```

## If no registered opposite-parity pair is allowed, the exact premium is one cell

Assume the design forbids using both spatial parities at any one registered time, but has enough cells on either side of every register. Then the exact optimum is **4e+3** for e errors. Indeed N=4e+2 would require d_i=c(−1)^i and would also require N=Σ|d_i|=8|c|, impossible. For construction write 4e+3=8c+k with k∈{3,7}. Put d_i=(−1)^i(c+[i<k]). Use |d_i| different cells at time i on only its indicated parity side. The alternating base contributes neither D nor adjacent sums. The added run, of odd length k, has D=1 and adjacent sums zero except for two boundary sums of 1. Hence the maximum absolute signed bias is exactly 1 and the cross-distance is (4e+3−1)/2=2e+1. This is a completely pair-free bank at every fault budget, not merely the partially paired ten-cell optimum.

This sharp one-cell premium goes beyond [Euler’s independently obtained multicolumn equality and weighted-pair theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/727b54b6ac807ebe1c7105bca02ae153de078da5). Scarce physical availability can rule out the construction; without enough cells on the prescribed side the exact distance formula remains the test.
