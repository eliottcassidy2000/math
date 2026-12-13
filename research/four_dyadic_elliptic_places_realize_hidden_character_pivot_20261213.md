# Four genuine dyadic elliptic places realize the hidden character pivot

[Euler's dyadic linear model](https://github.com/eliottcassidy2000/abstract-structures/commit/5835e7c32262bbba578cfd4eeef44e941ee0eb29) asks for an elliptic realization, rather than a 2-adic matrix drawn by hand. The [odd-prime construction](four_split_places_hidden_smith_pivot_and_height_20261213.md) works with a biquadratic character basis; the following choices make **2 split completely**, and all four characters have explicit global points. No claim of Mordell–Weil saturation is made.

## The four points

Take K=Q(√33,√161), E:Y²=X³−25X, and
```
P₀=(−4,6)
P₁=(27,24√33)
P₂=(805,1800√161)
P₃=(28,2√5313).
```
Here 33·161=5313 and both 33 and 161 are distinct independent squareclasses in Q. Their quadratic residues are 1 mod 8, so both are squares in Q₂ and the four sign embeddings give four completions K_v=Q₂. Each P_i is on E by direct substitution. The exact t=−X/Y valuations at twice these points are, in order, (2,3,3,2). These valuations do not depend on the embedding signs. Since the formal logarithm is an isomorphism on E₂(Q₂), doubling precisely the first and fourth once more gives
`B=(4P₀,2P₁,2P₂,4P₃)`
with all four t and log valuations exactly three. This uses the [formal logarithm at sufficient depth](https://www.math.ens.psl.eu/~benoist/refs/Silverman.pdf#page=150), not good reduction at 2 (which is not assumed).

Normalize logs by dividing by 8. The four columns across the four sign embeddings are H diag(λ_i), with H rows (1,ε,η,εη) and every λ_i a 2-adic unit. Thus their generated local image is literally the integral character lattice H Z₂⁴. For N≥1 replace the first generator by 2^N B₀+B₁ and keep the other three. The column is still primitive in each normalized coordinate. The resulting closure is exactly the dyadic lattice L_N of Euler's note: proper triple images are the same-parity triples at every precision; the full Smith factors are (1,2,2,2^(N+2)). The new defect is invisible in all proper projections, and the first full precision where it appears is modulus 8 on the **normalized logarithms**.

The same canonical-height contrast survives here. Distinct character points have zero pairings. Any nonzero trivial-character excursion in the modified subgroup has height at least 2^(2N) ĥ(B₀), attained by 2^N B₀. A compatible proper triple at normalized precision 2^k can be lifted without a trivial-character contribution and with height O(2^(2k)), uniformly in N: the three nontrivial columns already have the whole parity image, and their integer coefficients can be reduced modulo 2^k. Thus the baseline parity cost at 2 and the new hidden pivot are separate.

## Arbitrary Boolean size in the linear model

For the 2^r × 2^r Walsh matrix H_r, multiplying its constant column by 2^N leaves **every proper projection** unchanged, and replaces the largest Smith entry 2^r by 2^(N+r), leaving the other entries as before (2^j with multiplicity binom(r,j) for j<r). Indeed h₀−2^r e_i is an integral combination of nonconstant columns, for each omitted row i, by H_r⁻¹=H_rᵀ/2^r. For Smith, a row sign change and column permutation move the scaled column to the character indexed by the full set. Taking subset finite differences in the rows converts the unscaled matrix to diag((-2)^|A|) times the upper-triangular subset zeta matrix. The scaled last column can be cleared against all preceding columns using the integral inverse of the proper-set zeta submatrix. Its last entry then has absolute value 2^(N+r); the remaining block diagonalizes in the same way. Thus the new defect first appears at normalized precision 2^(r+1) for any N≥1. The explicitly constructed elliptic realization here is r=2 only.

## Exact doubling replay

```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a;};
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const z=gcd(a,b);return b<0n?[-a/z,-b/z]:[a/z,b/z];};
const M=([a,b],[c,d])=>Q(a*c,b*d),A=([a,b],[c,d])=>Q(a*d+b*c,b*d);
const S=(x,[a,b])=>A(x,[-a,b]),D=([a,b],[c,d])=>Q(a*d,b*c);
function v(n){if(n===0n)throw Error("zero");let k=0;while(n%2n===0n){n/=2n;k++;}return k;}
function val([a,b]){return v(a)-v(b);}
const got=[];
for(const [d,x,y] of [[1,-4,6],[33,27,24],[161,805,1800],[5313,28,2]]){
 if(x*x*x-25*x!==d*y*y)throw Error("curve");
 const X=Q(x),Y=Q(y),l=D(S(M(Q(3),M(X,X)),Q(25)),M(Q(2*d),Y));
 const U=S(M(Q(d),M(l,l)),M(Q(2),X)),V=S(M(l,S(X,U)),Y);
 got.push(val(U)-val(V));
}
if(got.join()!=="2,3,3,2")throw Error("depth");
```

A structural parallel from the [glued affine blueprint](https://github.com/eliottcassidy2000/math/blob/78fc80c7c6aad80326d840a007493493b792bbf6/05-knowledge/results/glued_xor_20260921_blueprint.md) is that a rational identity and an integral constraint can retain different information. The depth normalization here keeps the actual formal parameter rather than pretending a rational character change is invertible integrally. This example is not an absolute-shtuka construction.
