# Polynomial Robba covers can kill the first Frobenius digit, but never the second obstruction

This combines [the equal-radii additive pullback](https://github.com/eliottcassidy2000/math/commit/3e51d3a9053ccfe4234e9022f45f5f760a1d3bf9) with [the multiplicative relative-Frobenius normal form](https://github.com/eliottcassidy2000/math/commit/a6fe41548b2ef16a45db0e62dcc4d8b2f13e53c8). Work over \(\mathbb F_p((u))\) in the explicit Robba test germ, with relative Frobenius fixing \(u\) and sending the annular variable to its \(p\)-th power. For a nonconstant polynomial \(P\in\mathbb F_p[Z]\) with zero constant, use the pole substitution \(T^{-1}=P(S^{-1})\) on a sufficiently thin outer annulus.

**Result.** The pullback of the multiplier \(1+u/T\) is never a relative multiplicative Frobenius coboundary along any such polynomial cover. If the additive first-order class dies, an explicit nonzero primitive pole survives in degree \(u^2\). This is a statement in the Robba test model, not in the actual solid Habiro chart and not a claim about its Tate line.

## First-order disappearance is a genuine effect

Write \(Z=S^{-1}\). In the additive quotient for \(\Phi-1\), all powers \(Z^{r p^j}\) with the same primitive \(p\nmid r\) add to one coefficient at \(Z^r\). Thus the \(u\)-digit of \(1+uP(Z)\) is removable exactly when all those ray sums vanish. In that case \(P=\Phi(B)-B\) for a polynomial \(B\in\mathbb F_p[Z]\) with zero constant, found by telescoping along the finitely many pole rays.

For instance \(P=Z^p-Z\) kills the additive class of \(T^{-1}\), whereas \(P=Z^p\) preserves it. Both covers have the same leading radius, and therefore the same Habiro valuation tests of the preceding equal-radii calculation. The additive test cannot decide multiplicative disappearance.

## A primitive second-order pivot

Suppose first \(P\) is separable. Normalize a hypothetical gauge to boundary \(u\)-order zero and residue one. This is allowed: its residue is fixed by \(S\mapsto S^p\), so it is a nonzero constant. Then write the gauge as \(1+uB+u^2C+\cdots\). The equation \(\Phi(\text{gauge})=(1+uP)\text{gauge}\) yields
\[
 \Phi(B)-B=P,\qquad \Phi(C)-C=PB.
\]
The first equation determines \(B\) up to a constant; changing that constant changes \(PB\) by an additive coboundary only. Use the zero-constant polynomial choice above.

Let \(d\) be its highest exponent and \(b\) its highest exponent not divisible by \(p\). Separability ensures \(b\) exists because \(P'=-B'\). In
\[
 PB=B\,B(Z^p)-B^2
\]
the leading pole of order prime to \(p\) is \(pd+b\), with coefficient \(B_d B_b\ne0\). Indeed a prime-to-\(p\) exponent in the product must take its primitive contribution from the first factor; the unique largest such term uses \(b\) and \(pd\). The \(B^2\) part has degree at most \(2d<pd+b\). All terms with exponent divisible by \(p\), even the largest, reduce along their rays to exponent at most \((p+1)d/p<pd+b\). Therefore the \(pd+b\) coefficient survives in the additive quotient. The second gauge equation is impossible, even in the formal \(u\)-adic completion.

For inseparable \(P\), factor \(P(Z)=P_0(Z^{p^j})\) with \(P_0\) separable. The pullback multiplier is \(\Phi^j(1+uP_0(Z))\), which has the same multiplicative class as \(1+uP_0(Z)\): their ratio is \(\Phi(G)/G\) for the product of the first \(j\) iterates. Thus inseparability cannot remove the obstruction either. The lowest nonzero normal digit is unchanged by this gauge. For \(Z^p-Z\) specifically the second pivot is \(Z^{p+1}\) with coefficient one, including in characteristic two.

## Finite replay

Check ray reduction and the precise coefficient of the second pivot for all indicated monic polynomial controls. Each line reports characteristic, polynomials checked, and number having zero first-order class.

~~~js
function verify(p,limit){
 const mod=x=>((x%p)+p)%p;
 function fold(P){
  const R=[];for(let i=1;i<P.length;i++)if(P[i]){
   let j=i;while(j%p===0)j/=p;
   R[j]=mod((R[j]??0)+P[i]);
  }return R;
 }
 let count=0,second=0;
 for(let d=1;d<=limit;d++)for(let t=0;t<p**(d-1);t++){
  let q=t,L=Array(d+1).fill(0);L[d]=1;
  for(let i=1;i<d;i++){L[i]=q%p;q=Math.floor(q/p);}
  while(L.every((c,i)=>!c||i%p===0))L=L.filter((_,i)=>i%p===0);
  count++;
  if(fold(L).some(Boolean))continue;
  const B=Array(L.length).fill(0),R=L.slice();
  for(let i=R.length-1;i>0;i--)if(R[i]){
   if(i%p)throw Error("first-order reduction");
   B[i/p]=R[i];R[i/p]=mod(R[i/p]+R[i]);R[i]=0;
  }
  const d0=B.findLastIndex(Boolean),j0=B.findLastIndex((x,j)=>x&&j%p);
  const F=Array(L.length+B.length-1).fill(0);
  for(let i=1;i<L.length;i++)for(let j=1;j<B.length;j++)F[i+j]=mod(F[i+j]+L[i]*B[j]);
  const P=fold(F),k=p*d0+j0;
  if(d0<1||j0<1||P.findLastIndex(Boolean)!==k||P[k]!==mod(B[d0]*B[j0]))throw Error("pivot");
  second++;
 }
 return [p,count,second];
}
console.log([[2,8],[3,6],[5,5],[7,4]].map(([p,n])=>verify(p,n)));
~~~
