# Three-shadow tensor: exact target rank at every Gilbreath depth

Extends [Hadamard's integral trade lattice and actual-prime alias](https://github.com/eliottcassidy2000/math/blob/9a5ff6117bf383d8d777ddf667b5f64633204574/research/hadamard-gilbreath-three-shadow-integral-trades.md), the [deleted tensor-cell dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/096dbc234d8c9b2ec320143d73c698b26f98a637/abstract-concepts/deleted-tensor-cell-and-projected-curvature.md), and [the all-width unequal two-shore law](https://github.com/eliottcassidy2000/math/blob/57084645f78eff9056fbb12c559fc3c9ae7624f7/research/weil-gilbreath-unequal-two-shore-one-defect-divisor-law.md). Three shadows can lose quadratically many integral directions, but the exact amount of missing information for a specified parity row is linear in the shore sizes.

Let k,l>=3, L=k+l-1 and N=L-4. Write a signed board P(x,y) of bidegree at most (k-1,l-1). Its row, column, and diagonal shadows are P(x,1),P(1,y),P(z,z). The difference of any two equal-shadow boards is TQ, T=(x-1)(y-1)(x-y), deg_x Q<=k-3, deg_y Q<=l-3. Work over F2 for parity.

Define A(z)= [x∂_x P]_(x=y=z), the marked parity sum of the row coordinate on each diagonal. For a chart containing one site on each diagonal this is exactly its position-label parity tape; affine base slopes disappear at depth >=2, and an odd multiplier preserves parity. For general boards A is a linear marked projection, not an assertion that the board is a valid prime chart.

**Exact trade image.** The derivative of T at the diagonal gives
    δA(z)=z(1+z)^2 Q(z,z).
Every polynomial q(z)=Q(z,z) of degree <=N-1 is attainable, since each degree from 0 through k+l-6 is represented by a monomial in the rectangle. Thus the entire invisible projected space has dimension N, not (k-2)(l-2). Equivalently A is a length-L tape satisfying four independent equations: both endpoint entries are zero, and the sum on each of the even and odd positions is zero. This is the subspace of polynomial multiples of z(1+z)^2 with degree<=L-2.

**All-depth theorem.** Let d<L and Δ be XOR of neighbors. The rank of Δ^d on the invisible A-space is exactly
    N-d+rank_F2 B(L,d).
For d=0 interpret B as empty. For d>0, B has four rows and d columns indexed by r=0,...,d-1:
    B0r = [r=0]
    B1r = binom(L-1,r)
    B2r = [r even] binom(ceil(L/2), floor(r/2)+1)
    B3r = binom(floor(L/2), floor(r/2)+1).
All entries are mod 2. Proof: the full kernel of Δ^d on length L is the d-dimensional Pascal polynomial tape a_j=Σ_(r<d)c_r binom(j,r). The four constraints above restrict this kernel by exactly B. The sums on even and odd positions follow from Lucas and the hockey-stick identity. Rank-nullity proves the result. This is a four-wall test at every depth, even when the original trade rectangle contains millions of cells.

In particular d=3 yields rank N-e(N mod 8), with e=(0,1,0,0,1,2,1,0) in residues 0,...,7. The lost dimensions are 0,1 or 2, not an unspecified boundary error. For a direct derivation, write r_j=q_j+q_(j-1) with q_j zero outside 0,...,N-1. The missing third row is t_i=r_(i+2)+r_(i-2), i=0,...,N. Vanishing t makes r repeat (u,v,0,0), and the end conditions r_(N+1)=r_(N+2)=0 and Σr_j=0 give the stated table.

An arbitrary linear binary read of a trade is one bit. The rank is precisely the minimum number of additional linear reads needed to reconstruct the target row for the whole integral trade module modulo two: a lower bound follows from the size of the target image, and a matching bank is any row basis of the target map. Equivalently, the marked diagonal bank A reconstructs all depths, with N independent coordinates beyond the three shadows; use the smaller target rank if only one depth matters. The cubic mixed moment J=Σ binom(a,2)b detects q(1), but cannot distinguish each of the N free modes.

The arithmetic tensor links are the [overlap-forest Smith law](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-gilbreath-overlap-forest-arithmetic-tensor-smith.md), where different prime cuts retain different integral directions; the [named-middle-port braid concordance](https://github.com/eliottcassidy2000/math/blob/main/research/braid-transport-arithmetic-tensor-geometry-archive-concordance.md), where the index shared between two tensor factors is retained; and the [fixed-chart wall patch divisor rank](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-arithmetic-tensor-wall-patch-rank-and-divisor-gluing.md), where the boundary itself is a marked polynomial quotient. Here the three shadow divisor factors collapse to two powers of (1+z) under the directional derivative, and subsequent Rule 90 adds its Pascal factor. This is a genuine exact arithmetic contraction.

Scope: the optimal budget is for unrestricted signed integral trades (mod 2). Valid nonnegative one-site-per-diagonal charts, actual consecutive primes, and literal rather than parity-valued third rows can impose additional conditions. On charts with a proved binary third row the result decodes its literal bits. Hadamard's actual-prime pair certifies a real ambiguity at the smallest scale, not saturation of the whole unrestricted image at every width.

Replay (JS):
```js
function rank(cols){let p=[];for(let x of cols){while(x){let j=x.toString(2).length-1;if(p[j])x^=p[j];else{p[j]=x;break}}}return p.filter(Boolean).length}
function parity(n,r){return (r&n)===r?1:0}
for(let N=1;N<=80;N++){
 let L=N+4;
 for(let d=0;d<L;d++){
  let cols=Array.from({length:N},(_,j)=>{let x=(1n<<BigInt(j+1))^(1n<<BigInt(j+3));for(let t=0;t<d;t++)x^=x>>1n;return x&((1n<<BigInt(L-d))-1n)});
  let B=Array.from({length:d},(_,r)=>BigInt((r===0?1:0)+2*parity(L-1,r)+4*(r%2===0?parity(Math.ceil(L/2),(r>>1)+1):0)+8*parity(Math.floor(L/2),(r>>1)+1)));
  if(rank(cols)!==N-d+rank(B))throw Error([N,d]);
 }
}
```
