# The rational Bring-wheel RH test at any fixed power-spaced knots

Let W_p count missed residues of x^4(x+1) over F_p and w_p=30W_p-11p for p>5. For integers k,m>=1 with k<=2(m+1), define
```
A_m(X) = sum_(5<p<=X) (w_p/p)(1-p/X)^m.
```
**RH for E=50.a3 is equivalent to A_m(n^k)>=0 for every sufficiently large integer n.** Eventual boundedness below of the same samples is also equivalent. Every individual test is rational, or integral after multiplying by a positive denominator. For example use X=n^6 with m=2, X=n^8 with m=3, or X=n^12 with m=5. This extends the [rational area at quartic knots](https://github.com/eliottcassidy2000/math/commit/7ce3607d31d8903cbbfb71365efdff4c1ca447b8), but changes the kernel when the mesh changes. No eventual sign is established here.

## Forward implication

Use the [rational area asymptotic](https://github.com/eliottcassidy2000/math/commit/3e7c8946b97cea69d8675d4c5196656b2dbc5cb5): under RH, A_1(X)~(1/2)log log X. For m>=2,
```
A_m(X) = m(m-1) integral_0^1 t (1-t)^(m-2) A_1(t X) dt.
```
Indeed integrate (t-p/X) against m(m-1)(1-t)^(m-2) from p/X to 1. The weight integrates to one. Divide by log log X and use dominated convergence: at fixed t>0 the ratio tends to 1/2, and for all 0<t<=1, the continuous rational area is bounded in modulus by a constant times 1+log log(max(3,tX)). So A_m(X) has the same positive main term.

## The transform of the samples, not an interpolant

Consider D(s)=sum_(n>=1) A_m(n^k)n^(-s-1). Hasse and the bounded wheel branch term give w_p=O(sqrt p), so we can swap sums absolutely for Re(s)>k/2. Fix p and use T=p^(1/k) and the function f(x)=x^(-1-s)(1-(T/x)^k)^m for x>=T, extended by zero for x<T. Its integral is
```
p^(-s/k) * B(s/k,m+1)/k,
B(u,m+1)=m!/[u(u+1)...(u+m)].
```
For s on compact subsets of Re(s)>0, the discrepancy sum_(n>=1)f(n)-integral_0^infinity f(x)dx is O(T^(-Re(s)-m-1)). To see this use the [periodic Bernoulli form of Euler–Maclaurin](https://dlmf.nist.gov/2.10#i), or integrate against the mean-zero sawtooth and then its periodic primitives. The function and derivatives of orders below m vanish on both sides of its support boundary at T. The m-th derivative has bounded variation, with total variation O(T^(-Re(s)-m-1)) by scaling x by T: this counts its one jump and the integral of the absolute next derivative. Integrating by parts through the bounded (m+1)-st periodic Bernoulli kernel bounds the discrepancy by that variation. The integration at the possible integer endpoint gives no extra term because f(T)=0. The discrepancy is holomorphic for Re(s)>0, by locally uniform convergence of its original sum and integral.

Hence
```
D(s) = [B(s/k,m+1)/k] * sum_(p>5) w_p / p^(1+s/k) + H(s)
```
with H holomorphic on Re(s)>0. Indeed the absolute correction is bounded on compact sets by a constant times sum_p p^(-1/2-(Re(s)+m+1)/k), which converges under k<=2(m+1). The beta prefactor is nonzero in that half-plane and positive on its real axis. This bypasses positivity of any polynomial interpolation between knots.

## Converse by Landau's singularity argument

The cited rational-area proof identifies the prime series locally as log L(E,1+s/k) plus a function holomorphic on Re(s)>0 (prime powers beyond the first and bounded wheel terms converge absolutely there). If RH fails, a zero with real part >1 gives a logarithmic singularity at some s with Re(s)>0, which cannot be canceled by H or by the beta prefactor. Suppose the samples were bounded below. Adding a fixed constant to each sample makes them eventually nonnegative and changes D by that constant times zeta(s+1), holomorphic for Re(s)>0. Discarding finitely many negative samples adds an entire function. The corrected Dirichlet series has a strictly positive finite convergence abscissa because of the off-line singularity, so Landau's theorem forces a singularity at that real abscissa. It must come from a real zero of L, and approaching the abscissa from the right its log term tends to negative infinity with positive multiplier. A nonnegative Dirichlet series cannot do this. The functional equation then gives RH.

The same argument would allow eventual lower bounds by -C_epsilon n^epsilon for every fixed epsilon>0, since a chosen putative off-line zero has strictly positive shifted real part and one can add C_epsilon zeta(1+s-epsilon) with epsilon smaller than it. This is a robustness statement about the criterion, not an estimate for the wheel. The [signed Abel-versus-sharp comparison](https://github.com/eliottcassidy2000/abstract-structures/commit/c8245de383136dfc695a34af8bee1f6898978613) explains why a mere damped limit is insufficient: here the transform error must be holomorphic at each potentially offending zero.

## Finite exact sign checks

The replay below checks positive signs at the sixth-power knots n=2,...,5 and several early eighth-, tenth- and twelfth-power knots. It is only a finite check. Multiply by X^m and the positive product of primes to take signs in integers.
```js
function signs(knots){
 const L=Math.max(...knots.map(([k,n])=>n**k));
 const composite=new Uint8Array(L+1), W=[];
 for(let p=2;p<=L;p++)if(!composite[p]){
  if(p*p<=L)for(let j=p*p;j<=L;j+=p)composite[j]=1;
  if(p<=5)continue;
  let seen=new Uint8Array(p), hit=0;
  for(let x=0;x<p;x++){let t=x*x%p,y=t*t%p*(x+1)%p;if(!seen[y]){seen[y]=1;hit++}}
  W.push([p,19*p-30*hit]);
 }
 return knots.map(([k,n])=>{
  const X=n**k,m=Math.ceil(k/2)-1;let P=1n,A=0n;
  for(let [p,w] of W){if(p>X)break;
   A=A*BigInt(p)+P*BigInt(w)*BigInt(X-p)**BigInt(m);P*=BigInt(p);
  }return {k,m,n,X,sign:A>0n?1:A<0n?-1:0};
 });
}
console.log(signs([[6,2],[6,3],[6,4],[6,5],[8,2],[8,3],[10,2],[12,2]]));
```
