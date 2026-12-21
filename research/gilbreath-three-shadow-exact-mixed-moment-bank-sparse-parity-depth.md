# Exact mixed-moment decoder for three-shadow trades, sparse parity depth via binary tensor weight

Extends [Hadamard's three-shadow integral trade](https://github.com/eliottcassidy2000/math/blob/9a5ff6117bf383d8d777ddf667b5f64633204574/research/hadamard-gilbreath-three-shadow-integral-trades.md). The six-cell trade is not merely detected by a cubic binomial moment. There is an exact **minimal unimodular moment bank for every overlap**, and a sharp sparse-depth law over both characteristic zero and characteristic two. The latter depends on the dyadic size of the two Ferrers sides rather than only on the number of active switches.

Let k,l≥3 and the difference of two integral marked boards with equal row, column and diagonal shadows be
```
P(x,y)=(x−1)(y−1)(x−y) Q(x,y), deg_x Q<K=k−2, deg_y Q<L=l−2.
```
The coefficient array of Q in x,y is the named translated-trade register. Set X=x−1,Y=y−1 and express Q(1+X,1+Y)=Σ q_uv X^u Y^v (out-of-range q=0). Define binomial moments of P by
```
M_ij = Σ_(a,b) P_ab binom(a,i) binom(b,j).
```
They are exactly the coefficients of P(1+X,1+Y)=XY(X−Y)Q(1+X,1+Y).

## 1. Minimal all-level integral readout

Read exactly the KL mixed moments
```
M_(u+2,v+1),  0≤u<K, 0≤v<L.
```
The formula is M_(u+2,v+1)=q_uv−q_(u+1,v−1). So decode in increasing v:
```
q_uv = M_(u+2,v+1)+q_(u+1,v−1).
```
The triangular diagonal is one. Translating the binomial coordinates back to x,y is itself triangular with diagonal1. Consequently the complete mixed-moment decoder is integral **unimodular**, over Z and after reduction modulo every prime or arbitrary coefficient ring. It uses exactly as many scalars as the free trade module's rank; no smaller linear bank recovers every trade. Known shadows let one first subtract any fixed compatible representative board; the residual moments reconstruct the difference, not just detect that something changed.

The graded count is also sharp. At total moment degree D, the independent new coefficients have u+v=D−3, 0≤u<K,0≤v<L. Their count is the convolution of intervals of lengths K,L; the highest necessary total degree is K+L+1=k+l−3. Indeed the trade with shifted quotient X^(K−1)Y^(L−1) vanishes on all lower total degrees. This is the missing mixed direction at every level, with exact triangular Hilbert budget rather than adding all tensor coordinates.

## 2. Sparse translations over characteristic zero

Suppose Q has at most s nonzero monomial coefficients in the **unshifted** x,y basis. All moments of Q of total degree≤s−1 detect any such nonzero register. Choose a linear coordinate a+Rb injective on the rectangular support (R≥K). Its moments up through s−1 give a Vandermonde system on the at-most-s distinct support positions, which cannot all vanish. These linear-coordinate moments are linear combinations of the total-degree binomial moments. Therefore detecting any s-sparse trade requires at most degree s+2 of P (and unique recovery between two s-sparse candidates requires degree 2s+2). This is sharp when a board side has at least s positions: Q=(x−1)^(s−1) has s nonzero terms and first nonzero homogeneous degree s−1. For recovery, split the coefficients of (x−1)^(2s−1) into two groups of s, changing one group's signs, to obtain two sparse candidates whose difference has maximal order. Thus the three-degree trade defect is exactly the universal additional delay.

## 3. Sparse parity law over F2: sharp fractal delay

The characteristic-zero cutoff cannot be reused modulo2. A two-term Q=1+x^(2^j) becomes X^(2^j), invisible to low moments. The exact general parity cutoff is nevertheless simple.

Let wt(Q) count nonzero monomial coefficients over F2. For a nonzero Q with wt(Q)≤s define its order at (1,1) to be the least total degree with nonzero coefficient of Q(1+X,1+Y). Then the **largest possible order** is
```
T_s(K,L)=max{u+v: 0≤u<K, 0≤v<L, popcount(u)+popcount(v)≤floor(log₂ s)}.
```
Consequently the exact necessary and sufficient total moment degree for detecting every nonzero s-sparse parity trade is 3+T_s(K,L). For unique recovery among two s-sparse parity registers replace s by at most 2s (or the board size if smaller); sharpness follows by splitting a maximal-weight witness into two groups of at most s.

Proof. The shifted basis vectors (x+1)^u(y+1)^v have unshifted Hamming weight 2^(popcount u+popcount v) by Lucas's binary theorem. For any subset of such basis vectors, the minimum nonzero Hamming weight of their span equals the least of their individual weights. An elementary tensor induction proves the nontrivial direction. Embed the rectangle in a dyadic one. Splitting one highest binary digit of one coordinate writes any combination as A+(1+x^(2^h))B, with A and B supported below that binary digit and coming from the respective permitted basis slices. In unshifted coefficient halves this is (A+B,B). If A≠0 then wt(A+B)+wt(B)≥wt(A), bounded inductively by the minimum row weight in the A-slice. If A=0 then weight=2wt(B), bounded by the doubled minimum in the B-slice. This proves the statement for arbitrary selected basis subsets, including a non-dyadic rectangle embedded in it.

Now all polynomials of order at least t are exactly the span of shifted basis terms indexed by u+v≥t. The prior minimum-weight lemma says such a span contains a nonzero word of weight≤s iff it contains an individual basis vector of weight≤s. Taking the largest t gives the displayed formula. The factor XY(X+Y) in characteristic2 raises order by exactly3, since the initial homogeneous term's product is nonzero in the polynomial domain. This proves the cutoff, including sharpness over every rectangular size.

For a dyadic rectangle K=2^a,L=2^b, T_s is the sum of the largest floor(log₂ s) bit weights from the two multisets
```
{1,2,4,...,2^(a−1)} and {1,2,4,...,2^(b−1)}
```
(with all weights if the budget exceeds a+b). For equal dyadic sides K=L=N, two sparse parity switches can hide until degree N/2+3; four switches can hide until N+3; each doubling unlocks the next binary level. This is a precise removal of the hidden-bit cutoff ambiguity: the scale spacing is fractal, but no information is lost after the appropriate exact mixed read.

## 4. Finite replay of the sparse parity formula

```js
const pc=n=>{let c=0;while(n){n&=n-1;c++}return c};
for(let K=1;K<=4;K++)for(let L=1;L<=4;L++){
 let N=K*L,best=Array(N+1).fill(-1),masks=Array.from({length:N},(_,i)=>{
  let a=i%K,b=Math.floor(i/K),m=0;for(let u=0;u<K;u++)for(let v=0;v<L;v++)if((a&u)===u&&(b&v)===v)m|=1<<(u+K*v);return m
 });
 for(let x=1;x<1<<N;x++){let y=0;for(let i=0;i<N;i++)if(x>>i&1)y^=masks[i];let order=Infinity;for(let i=0;i<N;i++)if(y>>i&1)order=Math.min(order,i%K+Math.floor(i/K));best[pc(x)]=Math.max(best[pc(x)],order)}
 let running=-1;for(let s=1;s<=N;s++){running=Math.max(running,best[s]);let want=0;for(let u=0;u<K;u++)for(let v=0;v<L;v++)if(2**(pc(u)+pc(v))<=s)want=Math.max(want,u+v);if(running!==want)throw Error([K,L,s,running,want])}
}
```

Historical dictionary: the single cubic detector is generalized to the exact mixed lattice-overlap register (unimodular after centering); Lucas/Pascal Rule 90 supplies the tensor-weight induction and the power-of-four square subdivision; the old hidden-bit AMM model finds its precise sparse parity cutoff from the highest bits on two Ferrers sides. This reconstructs the missing direction of a fixed marked three-shadow board, including arbitrary integral multiplicities. The actual prime counterexample in Hadamard's work establishes the relevance of the register, but this result does not bound the infinite Gilbreath leading wall.
