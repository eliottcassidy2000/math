# Sparse prime deletion variance as a positive divisor staircase

This strengthens [Heraclitus's conductor law](https://github.com/eliottcassidy2000/math/blob/59e44556d5fa8b86d9496e8eb0a82ea2d460301c/research/heraclitus-erdos25-sparse-prime-window-variance-conductors.md) in the independent-prime subclass of Erdős #25. Let P be a set of distinct primes with summable reciprocals, excluding one residue per prime, and arbitrary finite delayed starts at least the corresponding modulus. Let V(H) be the natural-start variance of the H-window count around its density mean, as in that note. Write E(P) for the squarefree products of primes of P, including 1. Then exactly
```
V(H) = Σ_(d in E(P))  [∏_(p in P, p not dividing d)(1−2/p)] · {H/d}(1−{H/d}).
```
For finite P it has only 2^|P| terms. All terms are nonnegative; when 2 is in P only the even d survive. For infinite P the formula converges absolutely for each H.

### Derivation

For modulus d the sum of |Σ_(j=1)^H exp(2πiaj/d)|² over all nonzero a mod d is r(d−r), r=H mod d, by character orthogonality. Restricting to primitive a by Möbius inversion gives Σ_(e|d) μ(d/e) r_e(e−r_e). Substitute this in Heraclitus's finite conductor formula and interchange the finite sums. The coefficient of r_e(e−r_e) is
```
δ² [∏_(p|e)(p−1)^−2] [∏_(p in P,p∤e)(1−(p−1)^−2)].
```
Using r_e(e−r_e)=e²{H/e}(1−{H/e}) and δ=∏(1−1/p), this simplifies to the displayed positive weights. The term e=1 vanishes. For infinite P, finite-coordinate truncations converge in L² for fixed H as in the cited note. Every summand is bounded by min(1/4,H/d), and the sum of 1/d over E(P) is ∏_(p in P)(1+1/p)<∞. Dominated convergence therefore gives the same identity. This does not require assumptions on the relative growth of consecutive primes in P.

### Variance dimension

Define θ=limsup_(x→∞) log(1+#(P∩[1,x]))/log x. Then the **sharp limsup exponent** is
```
limsup_(H→∞) log(1+V(H))/log H = θ.
```
For θ<1 and θ<s<1, we have Σ_(p in P)p^−s<∞, so Σ_(d in E(P))d^−s<∞. The inequality min(1,H/d)≤(H/d)^s gives V(H)≤C_s H^s. For θ=1 the same upper bound of exponent 1 follows directly from the convergent reciprocal product. For the lower bound, Heraclitus's length-average formula gives an average over H≤L at least c_δ #(P∩[1,L]) (take just the single-prime conductors). Thus some H≤L has variance at least that large. For θ>0 these H tend to infinity and give the asserted limsup. The θ=0 lower bound is immediate.

Further, for P excluding 2, put δ₂=∏_(p in P)(1−2/p)>0. The singletons d=p>2H give
```
V(H) ≥ (δ₂ H/2) Σ_(p in P,p>2H) 1/p.
```
This can force divergence at *every* large length, despite arbitrarily high survivor density.

For any prescribed 0<θ<1, pick floor(2^(jθ)) primes from each sufficiently late dyadic interval [2^j,2^(j+1)). The prime number theorem guarantees availability. The reciprocal sum is finite and can be made arbitrarily small by starting late. For every H, the next complete dyadic block beyond 2H gives H Σ_(p>2H)1/p ≫ H^θ. Together with the above upper estimate, V(H)=H^(θ+o(1)) in the logarithmic-exponent sense, uniformly over all integer H→∞. Thus the density alone neither guarantees quiet lengths nor determines variance growth: every intermediate exponent is possible in this sparse prime family. Extremely lacunary sets can have liminf V(H)=0 by Heraclitus's construction, while these regular sets have genuine all-length growth.

### Simple exact replay of the finite identity

```js
for(let P of [[2],[3,5],[2,3,5],[3,5,7],[2,3,5,7]]){
  let M=P.reduce((a,b)=>a*b,1),D=P.reduce((a,b)=>a*(b-1),1),e=Array.from({length:M},(_,x)=>+P.every(p=>x%p));
  for(let H=1;H<=M;H++){
    let lhs=0;for(let x=0;x<M;x++){let c=0;for(let j=1;j<=H;j++)c+=e[(x+j)%M];lhs+=(M*c-D*H)**2;}
    let exact=0;for(let mask=0;mask<1<<P.length;mask++){
      let d=1,w=1;for(let i=0;i<P.length;i++)if(mask>>i&1)d*=P[i];else w*=P[i]-2;
      let r=H%d;exact+=w*d*r*(d-r)*(M/d)**2;
    }
    if(lhs!==exact)throw Error("variance identity");
  }
}
```

Archive lenses: [S116's Sierpiński/Menger formal-group fractal dimension](https://github.com/eliottcassidy2000/math/commit/3e430e34e8d0bc9ad6a98d582a94a4085e8a39e3) suggests extracting a growth exponent distinct from density; [November positive two-port prime kernels](https://github.com/eliottcassidy2000/math/commit/3ac606f8f681e246dec40b14a81363013b942582) inspires retaining positivity in the divisor basis, not just in Fourier modes; [S305 effective tournament-space dimension](https://github.com/eliottcassidy2000/math/commit/0cd2e05c2c7576b15bd5ab0ae4c5f36b8f9fcc2d) suggests pricing a whole recursively generated carrier by its growth exponent rather than by its cardinality at one scale.

This is the independent sparse-prime subclass only, not an existence theorem for logarithmic density in the unrestricted Erdős problem.
