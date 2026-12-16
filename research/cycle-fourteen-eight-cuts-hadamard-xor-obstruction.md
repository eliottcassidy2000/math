# C₁₄ needs eight cuts: a near-Hadamard XOR obstruction

In the [cycle interval theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/35b6eae5af858af1722ef01ccd2d1a680d8509ea/concepts/cut-codes/moore-cycle-hamming-length-intervals.md), fourteen edges are the gap in the seven-cut construction. For C₁₄ that gap is genuine: the exact number of distinct fixed pooled cuts is **eight**. This is a task about zero versus two marks with one wrong reply.

## General obstruction

If N is even, no binary code of length N, cardinality 2N−2 and minimum distance at least N/2 has XOR zero.

Take the sign vector of each word, so different vectors have nonpositive inner product. Form the graph of strictly negative inner products. Vectors from different components are mutually orthogonal. On each connected component the Gram matrix is positive semidefinite, with off-diagonal entries nonpositive. It has nullity at most one; if singular there is a linear dependence with strictly positive coefficients. This follows by applying Perron–Frobenius to a large scalar multiple of the identity minus the Gram matrix, irreducible by connectedness.

There are at least N−2 singular components because 2N−2 vectors have total rank at most N. A singular component of size two is an antipodal pair. One of size three is impossible: in every coordinate the positive relation would require one coefficient to be half the total, and at most one coefficient can be half. The two other sign vectors would then be equal. In a singular size-four component no coefficient can be half (that would again force repeated vectors), so exactly two signs in each coordinate are negative. Such a component has XOR zero.

Let p be the number of antipodal pairs. The number of singular components is at most p+floor((2N−2−2p)/4), hence p≥N−3. If p=N−1, the XOR is the all-ones word, since N−1 is odd. If p=N−2, the two other words are distinct and their XOR is nonzero, with the pairs canceling. If p=N−3 there must be a singular component on the four other words; its zero XOR leaves the all-ones word from an odd number of pairs. Every case contradicts zero XOR.

## Application and explicit upper witness

Seven cut signatures on C₁₄ would form a length-seven distance-three code of size fourteen, with XOR zero because they are differences of successive vertex labels around a cycle. Append the parity bit to each codeword, raising minimum distance to four and preserving zero XOR. Apply the obstruction at N=8. A solution with fewer than seven coordinates would also yield a length-seven code by constant padding, so none works.

With eight coordinates, use these fourteen unsigned binary words:
```
0, 7, 255, 242, 236, 217, 212, 225, 170, 120, 181, 78, 29, 62.
```
Their XOR is zero and their pair distances are at least three. The eight coordinate columns are nonzero and pairwise distinct, which gives eight distinct physical cuts after integration by prefix XOR. The following verifies the finite witness:
```js
const A=[0,7,255,242,236,217,212,225,170,120,181,78,29,62];
const pop=x=>x.toString(2).replaceAll('0','').length;
const cols=Array.from({length:8},(_,i)=>A.reduce((m,x,j)=>m|((x>>i&1)<<j),0));
if(A.reduce((a,b)=>a^b,0)||A.some((x,i)=>A.slice(i+1).some(y=>pop(x^y)<3))||
   cols.includes(0)||new Set(cols).size!==8)throw Error('bad witness');
```

The [Petersen pooled-cut test](https://github.com/eliottcassidy2000/math/blob/ca9cfcb702ba24ac6b946fed9a830feec6f42d28/research/moore-shared-edge-free-cut-decoder-hamming-seven.md) uses distance and closure; [balanced parity-blind spaces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/balanced-cut-parity-blind-spaces.md) separate an aggregate parity from pair distances; [opposite-port recovery](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/opposite-port-regular-tower-recovery.md) motivates the distinct coordinate check. No part of the obstruction depends on the availability of a pooled read in a literal Collatz table.
