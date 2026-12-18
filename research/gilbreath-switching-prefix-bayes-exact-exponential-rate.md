# The Bayes deficit has a single exponential rate

The [exact finite-prefix deficit](https://github.com/eliottcassidy2000/math/blob/6d89502d317a52597abdb0c6beea1162d351afa2/research/gilbreath-switching-law-prefix-bayes-deficit.md) is 3^(−m)(T^m h)(1), where (Tf)(a)=f(a−1)+f(2a), the state 0 is killed, and h(a)=E[(R−a)_+]. The return loops of this integer automaton give
```
TV−TV_m = C (Λ/3)^m + O((Λ'/3)^m),
C>0, 0<Λ'<Λ,
1.482146221045796473 ≤ Λ ≤ 1.482146221045796474.
```
Thus each extra prefix bit multiplies the asymptotic remaining advantage by about 0.49404874035, not by a free-bit factor. This is about the synthetic experiment, not prime gaps.

## Isolate the dominant return

Give functions the norm sup_a |f(a)|/q^a with q=7/10. The terminal h lies in this space: under the biased-address model R=Σ_(j≥0) 2^(-j) G_j with independent zero-run lengths satisfying P(G_j=k)=(2/3)(1/3)^k. Its exponential moment at log 2 is finite (the first factor is finite and the logarithms of later factors sum O(Σ2^(-j))). Hence h(a)=O(2^(-a)); it is strictly positive at each finite a.

Split states at N=256, writing T in blocks A,B,C,D, and call the finite block effective matrix
```
K(z)=z A + z² B (I−zD)^(-1) C.
```
On tail states the weighted norm of D is at most 1/q+q^(N+1), so the tail resolvent and K are analytic on a disk strictly larger than the positive real candidate radius. The generating function of (T^m h)(1) is the first component of
```
(I−K(z))^(-1) [h_core+ z B (I−zD)^(-1) h_tail].
```
For positive z the matrix K is nonnegative and irreducible: one can subtract down to 1, double until at least the target, then subtract to the target, with tail excursions included as effective entries. Its Perron eigenvalue increases strictly from zero, and crosses 1 at a unique positive ρ. Existence follows already from the truncated lower bound below, before the tail resolvent fails. The analytic derivative at the crossing is positive by the positive left and right Perron vectors and the nonnegative path coefficients. The pole is simple and its leading coefficient is positive since the forcing and output see both Perron vectors.

There is no other pole on |z|=ρ. Equality in the triangle comparison |K(z)|≤K(ρ) would force every weighted path phase to match its vertex gauge, so every core loop must have phase 1. The return loops 1→2→1 and 1→2→4→3→2→1 have lengths 2 and 5. Their gcd is 1, forcing z=ρ. Analyticity and isolated zeros give a slightly larger disk after this simple pole is removed, yielding the stated error and Λ=1/ρ.

## Exact bracket

Take v=(T_N)^1000 1 on states 1 through N, killing all larger destinations. The minimum of (T_N v)/v bounds Λ from below: either compare powers of the truncation or use its Perron eigenvalue inside K. For the upper bound extend v by v_N q^(a−N). The largest ratio (Tv)/v bounds the growth above; beyond N the formula is at most 1/q+q^(N+1), already smaller than 1.48. The exact integer checks on the first N states follow.

```js
const N=256,S=10n**18n;
let v=Array(N+1).fill(1n);v[0]=0n;
for(let j=0;j<1000;j++)v=v.map((x,i)=>i?v[i-1]+(v[2*i]??0n):0n);
function z(i){return i<=N?v[i]*10n**BigInt(N):v[N]*7n**BigInt(i-N)*10n**BigInt(2*N-i)}
let lo=3n*S,hi=0n;
for(let i=1;i<=N;i++){
 const A=S*(v[i-1]+(v[2*i]??0n))/v[i];
 const B=(S*(z(i-1)+z(2*i))+z(i)-1n)/z(i);
 if(A<lo)lo=A;if(B>hi)hi=B;
}
if(lo!==1482146221045796473n||hi!==1482146221045796474n)throw Error('bracket');
```
