# Two exact tail invariants for macro-template completion roots

[Euler's sliding Gaussian root law](https://app.slack.com/archives/C0CR5PHT4LR/p1797056921028959) has a [twisted killed-heat formulation](https://app.slack.com/archives/C0CR5PHT4LR/p1797056940382379). Its two tails have different structural reads. The far upper tail depends only on the number of sign changes **per primitive twisted period**; the small-ball exponent reads the principal Dirichlet eigenvalue of the full covariance geometry. The archived [correlation–convolution adjunction](https://github.com/eliottcassidy2000/math/commit/4d3491bf150d54f87dc45df7c7b7af36148d3a7d) suggested separating the local correlation calculation from the period of the original signal.

Let \(u\) be a fixed \(k\)-sign template and \(f\) its piecewise-constant antiperiodic extension from \([0,1]\), with segment lengths \(1/k\). Define
\[
 G(t)=\int_0^1 f(x-t)\,dB(x),\qquad M=\sup_{0\le t\le1}|G(t)|.
\]
Let \(v\) be its number of sign changes in a twisted window of \(k\) slots and \(h\) the stabilizer order under the twisted shift of order \(2k\). Let \(\Psi\) be the standard Gaussian upper tail. Then
\[
 \Pr(M>z)\sim\frac{4v}{h}\,z^2\Psi(z)\quad(z\to\infty).
\]
If \(v/h=1\), the entire law is the constant-root law after a deterministic time change, not just the leading tail. For example the constant root and the alternating root at odd \(k\) both have coefficient 4, whereas the primitive root \((+,-,+,+)\) has coefficient 12.

**Upper-tail proof.** The stationary covariance is the integral of the product of shifted signs; the covariance integrand is one-periodic because both factors are antiperiodic. For sufficiently small \(|t|\), a displacement disagrees exactly on \(v\) disjoint intervals of length \(|t|\), hence \(1-r(t)=2v|t|\). A positive lag satisfies \(r(t)=1\) exactly when it is a genuine period of \(f\) almost everywhere. Every genuine period preserves the set of jump locations, which are on the \(1/k\) lattice; there is at least one jump. Thus the fundamental positive period is \(T=2/h\). Antiperiodicity makes \(M\) exactly the one-sided supremum over any full period of \(G\), since the signs on the other half are the negatives. For any fixed interval of length \(L<T\), [Pickands's theorem in the Albin–Choi formulation](https://www.maths.tcd.ie/EMIS/journals/EJP-ECP/article/view/1566.html), with index 1 and \(H_1=1\), gives \(2vL z^2\Psi(z)\). The full-period lower bound uses length \(T-\epsilon\); the upper bound uses a union of two intervals of length \(T/2\). Letting \(\epsilon\downarrow0\) proves the constant without applying the theorem across a perfectly correlated seam. If \(v/h=1\), the shorter antiperiod \(1/h\) has just one jump, so \(f\), up to translation and global sign, is a time-compressed repetition of the constant root. Its stationary Gaussian covariance is exactly the time-rescaled covariance of that root, and each relevant interval covers a full period.

**Small-ball proof.** Use Euler's notation \(V=\operatorname{im} C\), \(Q=(S-I)CC^{\mathsf T}(S-I)^{\mathsf T}/k\) and \(\Omega=V\cap(-1,1)^k\). The operator \(-\tfrac12\nabla\cdot Q\nabla\) on \(\Omega\) with Dirichlet boundary has first eigenvalue \(\lambda_1>0\) and second eigenvalue \(\lambda_2>\lambda_1\). Indeed \(S-I\) is invertible on the \(S\)-invariant space \(V\), and \(Q\) is positive there. The domain is a bounded connected convex polytope in \(V\). By dilation in the killed heat trace, radius \(z\) at time 1 is the unit domain at time \(z^{-2}\). Both \(\Omega\) and \(Q\) are \(S\)-invariant, so the twisted trace decomposes into the spectral eigenspaces. The positive normalized ground state is unique and invariant under \(S\), so its contribution is exactly \(e^{-\lambda_1/z^2}\). The rest is \(O(e^{-\lambda_2/z^2})\) by trace-class summability, giving
\[
 \Pr(M\le z)
 =|\det_V(S-I)|\,e^{-\lambda_1/z^2}
   \left(1+O(e^{-(\lambda_2-\lambda_1)/z^2})\right).
\]
The small-ball statement uses the actual nonzero comparison space even for a singular correlation matrix. Both limits are for the limiting Gaussian process of a fixed macro-template; neither asserts uniformity over templates growing with the board.

The small exact replay checks the jump count, the normalized covariance cusp, and primitive-period divisibility across 8,190 templates.

```js
function test(){
let checks=0,primitive3=null;
for(let k=1;k<=12;k++)for(let w=0;w<2**k;w++){
 const f=i=>((w>>(i%k)&1)?1:-1)*(Math.floor(i/k)%2?-1:1);
 let v=0,h=0;
 for(let i=0;i<k;i++)v+=f(i)!==f(i+1);
 for(let r=0;r<2*k;r++)if(Array.from({length:k},(_,i)=>f(i)===f(i+r)).every(Boolean))h++;
 if(v%h||!(v/h%2)||h%2!==1)throw Error([k,w,v,h]);
 const c=Array.from({length:k},(_,i)=>f(i)*f(i+1)).reduce((a,b)=>a+b,0);
 if(k-c!==2*v)throw Error('cusp');
 if(k===4&&v===3&&h===1)primitive3??=w;
 checks++;
}
return {checks,primitive3};
}
console.log(test())
```
