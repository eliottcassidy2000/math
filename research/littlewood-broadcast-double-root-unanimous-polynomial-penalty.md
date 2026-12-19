# The unanimous unread-leaf influence has two polynomial exponents at the binary double-root boundary

[Riemann's extreme-field discriminant](https://github.com/eliottcassidy2000/math/blob/5a7868ccfe7b1331b23d23c2551b6427c553a886/research/riemann-broadcast-binary-extreme-fields-discriminant.md) identifies the boundary λ²=4pq for a binary tree, where λ=1−p−q>0 and p,q are the two flip probabilities of a strictly positive channel. [Gauss's unilateral-history construction](https://github.com/eliottcassidy2000/math/commit/aec70bcfa63094464c4846153e0b5e459cc7f27b) suggests asking not only for an exponential rate but for the polynomial correction on the actual transcript. Here is the exact correction at the degenerate root.

Leave one leaf at depth n unread. If q>p, condition every other depth-n leaf to be 1. If p>q, relabel states and use all zeros. Then the difference between the target leaf's two conditional probabilities, for root 0 versus 1, is
```
Θ(2^(−n) n^(−2))      when p ≠ q and λ²=4pq.
```
At p=q=1/4, the endpoint is a *triple* rather than a double root, and the same all-ones history gives
```
Θ(2^(−n) n^(−3/2)).
```
For example p=1/9, q=4/9 has bare λ=4/9, so the conditioned influence has strictly larger exponential base 1/2 even though this transcript is rare. These are statements about a single specified transcript, not the best possible transcript, the generic noise threshold, or an adaptive reconstruction lower bound.

## Proof

It suffices to take q≥p. Put f(x)=(q+(1−q)x)/(1−p+px). In a fully observed unanimous subtree with k remaining levels, write its likelihood ratio as U_k=s_k². Then U_0=∞ and s_(k+1)=F(s_k)=f(s_k²). The unread path has its own ratios R_0=1 and R_(k+1)=f(R_k) f(U_k): at each ancestor there is one partially observed child on the path and one fully observed unanimous sibling.

The difference between log R_k and log U_k shrinks geometrically after the first step. In fact both recursions use the same additive log f(U_k) for their second child, and log f is Lipschitz in log argument with constant ρ<1, the maximal tilted contraction. Both ratios are finite and positive at k=1. The log derivative with respect to log x of the normalized edge contraction D(x)=λ x/[(1−p+px)(q+(1−q)x)] is between −1 and 1. Thus the products of D(R_k) and D(U_k) for k=1,…,n−1 differ by an asymptotically positive constant factor. The actual target has additionally the bare last-edge contraction D(R_0)=λ. Composing the conditional binary transitions multiplies their row differences.

The fixed point factorization gives exactly
```
F(s)−s = −(s−1)(p s²−λs+q)/(1−p+ps²).
```
On λ²=4pq let s_*=sqrt(q/p). If q>p, the upper orbit converges to s_*>1 with contact order r=2; if q=p then s_*=1 and r=3. More explicitly e_k=s_k−s_*>0 obeys e_(k+1)=e_k−A e_k^r+O(e_k^(r+1)) for A>0. Taking differences of e_k^(−(r−1)) first yields order k, and then yields (r−1)Ak+O(log k) for r=2 and (r−1)Ak+O(sqrt(k)) for r=3. It follows that F'(s_k)=1−r/((r−1)k) plus a summable error (O(log k/k²) or O(k^(−3/2)), respectively). Therefore the derivative product has order n^(−r/(r−1)).

Finally D(s²)=s F'(s)/(2F(s)). The s/F(s) factors telescope to a positive bounded factor, leaving 2^(−n) times that derivative product. This proves both powers. In particular one cannot obtain the boundary correction by plugging the limiting field into the edge contraction and multiplying only the limit; the tangency leaves a nonsummable first-order defect in the product.

## Numerical sanity check, not the proof

```js
function scaled(p,q,n,a){
  const f=x=>x===Infinity?(1-q)/p:(q+(1-q)*x)/(1-p+p*x);
  let U=Infinity,R=1,s=0;
  for(let k=0;k<n;k++){
    s+=Math.log(2*(1-p-q)*R/((1-p+p*R)*(q+(1-q)*R)));
    const b=f(U); R=f(R)*b; U=b*b;
  }
  return Math.exp(s+a*Math.log(n));
}
for(const n of [256,1024,4096,16384])
 console.log(n,scaled(1/9,4/9,n,2),scaled(1/4,1/4,n,1.5));
```
