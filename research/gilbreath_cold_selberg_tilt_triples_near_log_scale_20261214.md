# Tilting the Selberg products triples the near-logarithmic scale

For k=floor(3 log X/log log X), the number of actual consecutive-prime starts in [X,2X] with k−2 successive exact full-gap changes of magnitude 2 is
```
O(X exp(−k/500)).
```
There is no first-gap cap. This improves the constants of the [product-truncated Selberg square](https://github.com/eliottcassidy2000/abstract-structures/blob/a1e0d00c2a14ad3d5cc47de638573f044063856d/abstract-concepts/gilbreath-selberg-square-full-near-log-prime-cold-tail.md); the result bounds the number of starts, not maximum run lengths.

## Use the same square, but count a tilted slice of its retained weight

Put L=log X, k=floor(λL/log L), choose fixed b>2, θ>0, and use L²<p≤L^b. If ν_p is the number of tuple offsets mod p, write g_p=ν_p/p and h_p=g_p/(1−g_p). Use the previous orthogonal functions f_p, with f_p=h_p on an allowed class and −1 on a forbidden class. For squarefree supported d set f_d=∏f_p, h_d=∏h_p. With R=X^a, H_R=Σ_{d≤R}h_d, the previous CRT square gives the bound X/H_R+O(R² exp(O_b(k))/H_R²). Its discrepancy bound does not depend on the new tilt: expand the square, charge O(k) per active prime, and Rankin-bound the squarefree divisor sum as in the cited proof.

Instead of requiring the *original* product measure to fall below R with positive probability, introduce independent selections with odds h_p p^(−θ/log L). Write
```
I = ∫_2^b exp(−θu) du/u,    J = ∫_2^b exp(−θu) du.
```
The normalizer is Z=∏(1+h_p p^(−θ/log L)). Uniformly for first gap ≤exp(ηk) and every marked sign word,
```
log Z = k(I+o(1)),
E log d = k log L (J+o(1)),
Var(log d)=O(k (log L)^2).
```
Indeed the offset pair product has log size O(k³); collisions give Σ(k−ν_p)/p≤O(k³/(L² log L))=o(k). Multiplying by log p costs at most b log L, and squared local densities sum to o(k). The remaining prime sums are weighted Mertens on u=log p/log L in the fixed compact band. For example, approximating the continuous weights by step functions reduces both main terms to Mertens differences on finitely many intervals.

Choose δ>0 with λ(J+δ)<a<1/2. Chebyshev gives tilted mass 1−o(1) on |log d−k log L J|≤δk log L, and this slice lies below R. Undo the tilt *on that slice*:
```
H_R = Z E_tilt[1_(d≤R) d^(θ/log L)]
    ≥ exp[k(I+θ(J−δ)+o(1))].
```
No assumption of probabilistic independence among actual primes or starts is used. This is only a product model for the existing CRT main term.

Finally, the [marked sign-word count](https://github.com/eliottcassidy2000/math/blob/deae40c54336f82e2c48aaebe9594b39d7a1551f/research/gilbreath_cold_sign_wheel_integer_weights_20261214.md) is O(1.23^k). Small first gaps yield O(exp[(log 1.23+η)k]) tuples. Large first gaps are charged to disjoint intervals, at most O(X exp(−ηk)+1). Thus it suffices to have I+θ(J−δ)>log 1.23+2η. The total CRT error is X^(2a+o(1)), smaller than the claimed bound.

## Rational certificate for λ=3

Use θ=187/200, b=10, δ=1/10000, a=497/1000, η=1/500. Then 3(J+δ)<0.497 and I+θ(J−δ)>0.2121>log 1.23+0.004. The integral is bounded below by the 800 right-endpoint rectangles of width 1/100. The alternating log series through order five gives log 1.23<0.2071. The following uses fixed-point outward rounding and alternating exponential bounds.

```js
function verify(){
  const Q=10n**27n;
  function expSeries(k){
   let n=1n,d=1n,pt=1n,pb=1n;
   for(let j=1n;j<=BigInt(k);j++){
    pt*=-187n;pb*=20000n*j;
    n=n*(20000n*j)+pt;d=pb;
   }
   return [n,d];
  }
  const [a,b]=expSeries(5),[c,d]=expSeries(4);
  const lo=Q*a/b,hi=(Q*c+d-1n)/d;
  let x=Q,y=Q,L2,U2,IL=0n;
  for(let i=1;i<=1000;i++){
   x=x*lo/Q;y=(y*hi+Q-1n)/Q;
   if(i===200){L2=x;U2=y;}
   if(i>200)IL+=x/BigInt(i);
  }
  const JL=200n*(L2-y)/187n, JU=(200n*(U2-x)+186n)/187n;
  const dJ=Q/10000n;
  const rate=IL+187n*(JL-dJ)/200n;
  if(3n*(JU+dJ)>=497n*Q/1000n)throw Error("tilted mean too high");
  if(rate<=2111n*Q/10000n)throw Error("rate too low");
  return [Number(JL)/Number(Q),Number(JU)/Number(Q),Number(IL)/Number(Q),Number(rate)/Number(Q)];
}
verify();
```

In the unlimited fixed-band limit b→∞ and a→1/2, one can approach the tilt specified by λ e^(−2θ)/θ=1/2; its exponent is ∫_2^∞ exp(−θu) du/u + e^(−2θ). It is a rate for this available sieve argument, not a sharp threshold for consecutive primes. The archive's [sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/sparse-exception-charging) keeps the large gaps outside the tilt; [imbalance weights](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/imbalance-phase-ideal-weights.md) prompted changing measure rather than counting the marks uniformly; [the mismatch slope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/mismatch-alignment-slope.md) prompted treating the budget and the returned rate separately.
