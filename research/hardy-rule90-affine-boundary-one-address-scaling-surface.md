# Rule 90 wide boundary: one dyadic address and a scaling surface

In the [full clipped-core sum](https://github.com/eliottcassidy2000/math/blob/c3e9ebaae28d0fa4d086d0afe8ea8c8b4f9923ef/research/hardy-rule90-entire-affine-deficit-logarithmic-evaluator.md), let P be the leading binary power of T, k>=2T, B=2P−T, and K=max(0,4P−k). Put p0=the least dyadic power >=B. If p0>P/2 the deficit is zero. Otherwise put c=log₂(P/(2p0)), n=ceil(K/2), and m=min(n,p0−B+1). The deficit is exactly

    c n(K−n+1) + m(K−m+1).

Thus only the dyadic address of the time shortfall and two arithmetic-progression lengths are needed. This replaces the logarithmic sum by a fixed number of integer operations once the address is found.

Indeed K<=2B, and every active p has p>=B, so only the J=0 term of the previous sum can be positive. In the smallest group p0, the allowed a are 0 through p0−B. In every larger dyadic group p>=2p0, the upper bound p/2−1 is at least B−1 and the progression already ends there. Consequently all c larger groups give the same complete positive sum, and only the first group can truncate it.

## Dyadic limiting surface

Scale b=B/P and x=K/P, so 0<=x<=2b. If b>1/2 the surface is zero. Otherwise take v=least dyadic power at least b, c=log₂(1/(2v)), and μ=min(x/2,v−b). The normalized deficit has the limiting surface

    c x²/4 + μ(x−μ).

For the exact scaled integer inputs above, the uniform error after dividing by P² is O(log(P)/P): n and m differ from P times their target by at most one, and c<=log₂P. The surface is continuous at each dyadic b, because one disappearing complete group becomes a full contribution in the newly entered smallest group. At b approaching zero the bound O(b² log(1/b)) gives continuity with value zero. In the overlapping width region k>=3P, the [Rule 150 affine count](https://github.com/eliottcassidy2000/abstract-structures/blob/4d6206da53f8698e029221cc37006dd6784d03d3/abstract-concepts/rule150-singleton-cumulative-word-birth-counts.md) is already exact, so the displayed Rule 90 deficit also measures the precise excess in the cross-rule cancellation identity 2C150−C90.

## Evaluator

~~~js

function closed(T,k){
 const P=2**Math.floor(Math.log2(T)),B=2*P-T,K=Math.max(0,4*P-k);
 const h=Math.ceil(Math.log2(B)),p=2**h,e=Math.floor(Math.log2(P))-1;
 if(h>e)return 0;
 const N=Math.ceil(K/2),M=Math.min(N,p-B+1);
 return (e-h)*N*(K-N+1)+M*(K-M+1);
}

~~~

Checked against the independent grouped sum at 22,865 time-width pairs with 2<=T<=256 and 2T<=k<=4P. The claim concerns counting spatial words of a public additive automaton, not the stationary Rule 30 center.
