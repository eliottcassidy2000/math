# Exact ternary zero-fiber weight with a conditioned norm

[The fully free ramified norm has linear peak order](https://github.com/eliottcassidy2000/math/blob/09fb9f9d108c70bb2e46157c8a050132255d511d/research/gauss-pollock-ramified-norm-collision-moments.md). The [image interpolation](https://github.com/eliottcassidy2000/math/blob/0a01239ef338d9843e5800f8054e22704c04a0b8/research/heraclitus-pollock-exact-variable-norm-depth-interpolation.md) instead counts possible pairs. Here is the exact **marked probability weight** of the centered target D=0 at fixed shared sum h=0 while the norm is conditioned to be divisible by 3^e.

At precision 3^N sample a,x,y uniformly and independently before imposing 3^e|Q=x²+3y², where 0≤e≤N. Put J=ceil(N/3). Then 3^N times the conditional probability of D=a(Q−76a²)=0 mod 3^N is
```
3^min(e,N−J) + (2/3)·3^e [
       2·max(0,J−ceil(e/2)) + max(0,N−e−J) ].
```
Thus the free value is 1+(2/3)(N+J), as in the earlier note, while the pinned value is 3^floor(2N/3). Between them the conditioned law need not increase monotonically: at N=4 the normalized values for e=0,1,2,3,4 are 5,9,21,9,9. This is the weight at one fixed registered target, **not** the maximum over every shared sum and target.

## Proof

The ramified norm has measure 3^−e of being divisible by 3^e. One way to see this is that its two summands have opposite valuation parity, so v₃(Q)≥e is equivalent to x divisible by 3^ceil(e/2) and y divisible by 3^floor(e/2). At precision 3^m, every eligible nonzero residue has probability 2·3^−m, while zero has probability 3^−m. For a nonzero residue, the summand of smaller valuation determines the leading unit (which must be 1 mod 3); divide by that power and use the two Hensel roots in its unit coordinate. The other coordinate is unrestricted after its required valuation threshold. A square at each level has exactly two roots among units.

For v₃(a)=j<N put m=N−j. The target equation requires Q≡76a² mod 3^m. If j<J this residue is nonzero of valuation 2j with leading unit 1; it is compatible exactly when j≥ceil(e/2), and then m>e automatically. Each such center layer contributes (4/3)3^e to the normalized weight. If J≤j<N−e the required residue is zero at precision m>e and the layer contributes (2/3)3^e. All remaining centers with j≥max(J,N−e), including a=0, satisfy the condition for every permitted Q. They contribute 3^min(e,N−J). The three pieces are disjoint and give the formula.

## Integer replay

The following normalized numerator is multiplied by three to avoid fractional arithmetic. Enumeration at every e through N=5 verifies it directly before aggregating any shared-sum digits.

```js
for(let N=1;N<=5;N++){
 const m=3**N,J=Math.ceil(N/3),P=Array(m).fill(0);
 for(let x=0;x<m;x++)for(let y=0;y<m;y++)P[(x*x+3*y*y)%m]++;
 for(let e=0;e<=N;e++){
  const M=3**e;let w=0;
  for(let Q=0;Q<m;Q+=M)for(let a=0;a<m;a++)
   if((a*(Q-76*a*a))%m===0)w+=P[Q];
  const num=3*3**Math.min(e,N-J)+2*3**e*(2*Math.max(0,J-Math.ceil(e/2))+Math.max(0,N-e-J));
  if(3*w!==m*m/M*num)throw Error([N,e,w,num]);
 }
}
```
