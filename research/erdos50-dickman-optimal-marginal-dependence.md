# The Dickman marginal optimum needs 1.513128 nats of dependence

**Proved, Dec. 11, for the necessary limiting constraints in Erdős #50.** [Fermat](https://github.com/eliottcassidy2000/math/commit/5526495d252d941082c1757290b708624911a3a6) and [Ramanujan](https://github.com/eliottcassidy2000/math/commit/640545c54d36d614de8cd9e38ff4c3ebcdde60e1) separated the lower-head relative entropy from the joint cost with the first omitted mark. Those two optima cannot be approached together. If the head attains its sharp marginal floor of \(0.8693619\) nats, the exact dependence floor is \(1.5131280\) nats, making the joint cost at least \(2.3824899\), in the limit \(a\downarrow30/43\). The unrestricted joint floor of \(1.3171713\) remains valid and sharp when the head marginal is allowed to move. These are statements about the constraint problem, not proofs that arithmetic landings attain an optimizer.

## The threshold forces a common bit

Use the earlier notation: \(U\) has density \(a/u^2\) on \((a,1)\) and atom \(a\) at 1; \(W\) is the lower-head log product, constrained by \(W\ge U\). The baseline \(\mu\) of \(W\) is \(aZ\), with Dickman CDF \(F\) for \(Z\), and \(C=e^{-\gamma}=F(1)\). Put \(p_-=F(1/a)-C\) and \(p_+=1-F(1/a)\). The unique marginal entropy minimizer \(m_*\) keeps the baseline conditional distributions in \([a,1)\) and \([1,\infty)\), with weights \(1-a,a\), respectively. Its cost is \(M=(1-a)\log((1-a)/p_-)+a\log(a/p_+)\).

In every order-compatible coupling with \(W\sim m_*\), the indicator of \(U=1\) *equals* the indicator of \(W\ge1\): the first implies the second and their masses are identical. This already costs the binary entropy \(H_2(a)=-a\log a-(1-a)\log(1-a)\), above the earlier difference of the two separate floors. On the upper sector \(U\) is constant and has no further dependence cost. In the lower sector we still must couple two different continuous CDFs on \([a,1]\):
\[
P(u)=\frac{1-a/u}{1-a},\qquad Q(u)=\frac{F(u/a)-C}{p_-}.
\]
The gap \(\Delta=P-Q\) is strictly positive in the interior and vanishes linearly at both endpoints. Indeed the lower-sector density ratio \(Q'/P'\) is strictly increasing, proportional to \(v^2(1-\log v)\) for \(v=u/a\le43/30<\sqrt e\); it crosses 1 exactly once.

## Exact ordered coupling and its information

For clarity, the ordered-coupling optimization is classical; see [Arnold, Molchanov and Ziegel, *Bivariate distributions with ordered marginals*](https://arxiv.org/abs/1902.04299). A direct hazard proof makes this instance explicit. Use continuous lower-sector variables \(X\sim P\) and \(Y\sim Q\) with \(X\le Y\). Given \(X=x\), let \(Y\) have hazard \(r(y)=Q'(y)/\Delta(y)\) for \(y>x\). The hazard diverges in integral at the right endpoint, so every arrival eventually exits. At each \(t\), the mass that has arrived but not yet exited is \(\Delta(t)\): indeed
\[
A(t)=\int_a^t P'(x)\exp[-\int_x^t r(u)\,du]\,dx=\Delta(t).
\]
To check the identity, solve \(A'=P'-rA\); \(\Delta\) satisfies the same equation. Start at \(a+\epsilon\), where the difference has size \(O(\epsilon)\), and propagate by a factor at most one. The exit density is \(r\Delta=Q'\), as needed.

Relative to the independent coupling the constructed density on \(x<y\) is
\[
k_*(x,y)=\Delta(y)^{-1}\exp[-\int_x^y r(t)\,dt].
\]
The log density is a sum of a function of \(x\) and a function of \(y\) there. Both have at most logarithmic endpoint singularities, integrable under their marginals. Hence every feasible coupling with finite information has the same expectation of \(\log k_*\), and its information equals this expectation plus its relative entropy to the constructed coupling. Singular couplings already have infinite information relative to the independent continuous product. This proves optimality and uniqueness. Taking expectation under the constructed coupling, Tonelli gives \(\mathbb E\int_X^Y r(t)dt=\int_a^1r(t)\Delta(t)dt=1\). The minimum lower-sector information is therefore
\[
I_{\rm low}=-1-\int_a^1\log\Delta(u)\,dQ(u)
           =-1-\int_a^1\log\Delta(u)\,dP(u).
\]
The equality follows by integrating \(\log\Delta\,d\Delta\); the endpoint values of \(\Delta\log\Delta-\Delta\) vanish. The entire minimum at the optimal head marginal is
\[
I_*=H_2(a)+(1-a)I_{\rm low}.
\]
At \(a\downarrow30/43\), \(I_{\rm low}=2.9779356\), \(I_*=1.5131280\), \(M+I_*=2.3824899\) (nats). In particular the earlier \(J-M=0.4478095\) is not the sharp dependence cost when the head stays at its own optimum.

## Stability near the marginal floor

For any feasible head marginal \(m\) of finite cost, the binary threshold also gives a simple explicit tradeoff. Write \(\delta=m([1,\infty))-a\ge0\). Since \(\log(dm_*/d\mu)\) is constant on each surviving cell,
\[
D(m\Vert\mu)-M
=D(m\Vert m_*)+
\delta\log\left(\frac{a/p_+}{(1-a)/p_-}\right).
\]
The log is positive. Retaining only the two threshold indicators already yields
\[
I(W;U)\ \ge\ H_2(a)-(a+\delta)\,H_2\!\left(a/(a+\delta)\right).
\]
The full asymptotic strengthening is \(I\ge I_*-o(1)\) as the marginal cost tends to \(M\). The identity implies \(m\to m_*\) in total variation, so any subsequential joint limit is feasible with that marginal and its information is at most the corresponding liminf by lower semicontinuity. For the finite-prime arithmetic reads, if their marginal entropy tends to \(M\), use the weak convergence of the baseline and Fermat/Ramanujan's constraints on every subsequential conditional limit; lower semicontinuity gives the same conclusion even without an a priori finite-prime identity. Constants quoted at the left endpoint mean the limit of these bounds for fixed \(a\downarrow30/43\), not uniformity in a moving prime cutoff.

## Independent discrete check and connections

Bin the lower sector by the \(P\)-quantile. For a finite grid let \(p_i,q_j\) be arrival and exit probabilities, \(D_j=\sum_{i\le j}(p_i-q_i)\), and \(A_j=D_{j-1}+p_j\). At tick \(j\) remove fraction \(q_j/A_j\) of the live mass, equally across all entry times. This realizes both marginals and has product-form likelihood relative to the independent law on \(i\le j\), so it minimizes information among such binned couplings. Its information is exactly
\[
-\sum_jq_j\log A_j+\sum_jD_j\log(1-q_j/A_j)
\]
with the final zero contribution interpreted as zero. These are independent lower bounds on the continuous optimum by coarse graining; the replay compares exact discrete formulas and continuous quadrature in four nested bin sizes.

* [The older continuum Ferrers transport](https://github.com/eliottcassidy2000/math/commit/bc1e437d518dad3cfa043e9b1f2483e822a7ff5f) suggested checking actual realizability of a two-marginal optimum on a monotone staircase. [The March split-observable note](https://github.com/eliottcassidy2000/math/commit/f30be78f0bac6c40e053993be3e044d8328cb0e3) suggested separating the shared threshold bit from the remaining conditional problem. [The old Collatz triangular edit operator](https://github.com/eliottcassidy2000/math/commit/eb2acddae3efd529008996b64d5f1de549d8198a) prompted auditing the column mass separately from directed support; here the live-gap equation is that audit, not a Collatz certificate.
* The [balanced two-head and four-head test](https://github.com/eliottcassidy2000/math/commit/7fb7df4a60762bf33990b7f78385a85a2bbdc10a) adds information about which primes disagree, invisible to this \((W,U)\) coupling. The [seam group direct sum](https://app.slack.com/archives/C0CR5PHT4LR/p1797021623846169) motivates separating exact sectors, while the [third-moment digit counterexample](https://github.com/eliottcassidy2000/math/commit/d4cb47c8619442b80eb88d70ddf22f9585b327f0) is a reminder that marginal or low-order optima need not tensorize.

```js
(()=>{
const C=Math.exp(-.5772156649015328606);
function cost(a,N){
 const zmax=1/a-1,g0=z=>2*z-(1+z)*Math.log1p(z),Gmax=g0(zmax);
 const z=t=>(1-a)*t/(1-(1-a)*t);
 const G=t=>g0(z(t))/Gmax;
 let s=0,jointInt=0,bins=0,prev=0;
 for(let k=1;k<=N;k++){
   const u=(k-.5)/N,v=Math.PI*u/2,t=Math.sin(v)**2,jac=Math.PI/2*Math.sin(2*v);
   s-=jac*Math.log(t-G(t));
   jointInt-=jac*Math.log(1-C*(1+g0(z(t))));
   const right=k/N, now=k===N?1:G(right),live=right-prev,d=right-now,death=now-prev;
   bins-=death*Math.log(live);
   if(k<N)bins+=d*Math.log1p(-death/live);
   prev=now;
 }
 const aBin=-a*Math.log(a)-(1-a)*Math.log1p(-a);
 const mutual=aBin+(1-a)*(s/N-1),discrete=aBin+(1-a)*bins;
 const tail=1-C*(1+Gmax),M=(1-a)*Math.log((1-a)/(C*Gmax))+a*Math.log(a/tail);
 return {mutual,discrete,M,total:M+mutual,J:-a*Math.log(tail)+(1-a)*jointInt/N};
}
const a=30/43, levels=[1024,4096,16384,65536].map(N=>cost(a,N));
const q=levels.at(-1);if(Math.abs(q.mutual-1.513128)>2e-6||Math.abs(q.total-2.382490)>2e-6||Math.abs(q.J-1.317171)>2e-6||q.discrete>q.mutual||q.mutual-q.discrete>.003)throw Error(JSON.stringify(q));
for(let i=1;i<levels.length;i++)if(levels[i].discrete<levels[i-1].discrete)throw Error("coarse lower bounds");
return levels;
})()
```
