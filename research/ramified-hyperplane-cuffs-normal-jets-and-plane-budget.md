# Ramified hyperplane cuffs: normal derivatives and an exact ordinary-input budget

[Fermat's intermediate-ramification criterion](https://github.com/eliottcassidy2000/math/commit/10ec4b52bfb5c9b15848b2ce16275f06590054d8) reduces the finite Fourier bank to truncated symbols. For hyperplanes we identify its dual as a **highest-order normal-derivative read**, and prove an exact all-prime budget in dimension three: for ordinary \(p\)-adic integer inputs, **\(p+1\) rank-two cuffs are necessary and sufficient**. For \(p=5\), the exact three ramification budgets (ordinary, intermediate quadratic, full cyclotomic inputs) are **6, 9, 15**. This is a finite model, with no implication for analytic gluing or the absolute shtuka.

## The dual normal-derivative read

Let \(A=\mathbb F_p[X_1,\ldots,X_d]/(X_i^p)\), with perfect socle pairing between complementary degrees given by the coefficient of \(\prod X_i^{p-1}\). For a hyperplane \(U=\ker\alpha\), let \(S_U\) be its top symbol, namely \(\prod_{i=1}^{d-1}u_i^{p-1}\) in an adapted basis. If the input uniformizer has cyclotomic valuation \(e\), put \(k=e-1\). The degree required by the bank theorem is \(D=(d-1)(p-1)-k\); its dual sits in degree \(p-1+k\). All order-\(k\) derivatives of \(S_U\) span \(A_D(U)\), since in an adapted basis their nonzero coordinate derivatives are nonzero multiples of every permitted monomial. Integration by parts for the socle pairing gives
\[
\langle \partial^\beta S_U,f\rangle=(-1)^k\langle S_U,\partial^\beta f\rangle,\qquad|\beta|=k.
\]
This follows one derivative at a time because a product in degree one above the socle is zero. On degree \(p-1\), pairing with \(S_U\) is evaluation at the normal \(\alpha\), up to a nonzero normalization: all \(U\) directions evaluate to zero and the complementary direction can be normalized to 1. Thus completeness is equivalent to injectivity of
\[
f\longmapsto\big(\partial^\beta f(\alpha_i):|\beta|=e-1,\ i\text{ a cuff}\big)
\quad\text{on }A_{p+e-2}.
\]
The derivatives at this order are well-defined for representatives modulo \(X_i^p\): the derivative of a Frobenius factor is zero and the remaining factor has degree \(e-2\), below the order being read. This compares well with [multiplicity interpolation](https://arxiv.org/abs/0901.2529), but **only** the highest derivative is tested, not a full jet. In fact the radial contraction there is zero: Euler's identity on a derivative of order \(e-2\) has degree \(p\). For \(p=3,e=2\) the read is the independently obtained [cubic-gradient test](https://app.slack.com/archives/C0CR5PHT4LR/p1797029136114899) modulo Frobenius cubes.

## Ordinary coefficients on a three-dimensional cube

Now \(d=3,\ e=p-1\); the primal symbol degree is exactly \(p\). Each cuff \(A_p(U)\) is killed by its constant directional derivative \(D_\alpha\) on the *primal* polynomial. Suppose there are \(p\) distinct normals. The commuting operator \(\prod_i D_{\alpha_i}\) annihilates the union span of all these cuffs. It is a **nonzero** linear functional on \(A_p\): its symbol is a product of \(p\) pairwise nonproportional degree-one factors. The only polynomials of degree \(p\) that vanish in the truncated algebra are linear combinations of pure \(p\)-th powers, each of which is itself a \(p\)-th power of one linear form over \(\mathbb F_p\). Unique factorization rules out such a product. Pairing the differential symbol with monomials of exponents less than \(p\) is nondegenerate because those factorials are units. Thus every \(p\)-bank fails. A smaller bank can be extended to \(p\) distinct normals, so fails too.

For attainment take \(p\) distinct planes through the \(Z\)-axis and the additional plane \(Z=0\). Each plane through the axis is spanned by \(Z\) and one linear form \(L(X,Y)\). In degree \(p\) it contributes \(Z^j L^{p-j}\) for each \(1\le j\le p-1\). For every \(j\), any \(p\) distinct projective \(L\)'s span the full binary degree-\((p-j)\) space by Vandermonde, since the degree is at most \(p-1\) and multinomial scalings are units. This produces every term with positive \(Z\) exponent, and the extra plane gives all remaining terms. The exact budget is \(p+1\).

More generally \(m\) distinct normals on a common projective line give rank \(\sum_{a=1}^{p-1}\min(m,a+1)\) in this model, by the same direct sum over \(Z\) exponents. One off-line normal adds exactly \(p-1\): projecting to \(Z=0\) is an isomorphism on its underlying two-plane and on that plane's truncated degree \(p\), so all its contributions are independent modulo the common-line bank.

## Intermediate quinary budget

For \(p=5,e=2,d=3\) the read is the gradient of a degree-five form modulo pure fifth powers. Its space has dimension 18. Each normal supplies at most two independent gradient coordinates by the radial identity, so nine are necessary. The explicit nine normals in the replay have rank 18. For \(e=1\), the dual test is ordinary evaluation in degree four on the projective normal plane. The lower bound is 15 and the affine simplex of normals with coordinate sum four gives a unisolvent 15-point bank, by binomial interpolation. This proves \(6,9,15\). The replay also gives a sharp 17-cuff \(e=2\) bank at \(p=7\), the dimension lower bound there.

```js
(() => {
const cases=[[5,2,[[1,0,0],[1,1,0],[1,2,0],[1,3,0],[1,0,1],[1,1,1],[1,2,1],[1,0,2],[1,1,3]]],[7,2,[[1,0,0],[1,1,0],[1,2,0],[1,3,0],[1,4,0],[1,5,0],[1,0,1],[1,1,1],[1,2,1],[1,3,1],[1,4,1],[1,0,2],[1,1,2],[1,2,2],[1,0,3],[1,2,4],[1,0,5]]]];
for(const p of [2,3,5,7,11,13,17,19])cases.push([p,p-1,Array.from({length:p},(_,t)=>[1,t,0]).concat([[0,0,1]])]);
cases.push([5,1,Array.from({length:5},(_,a)=>Array.from({length:5-a},(_,b)=>[a,b,4-a-b])).flat()]);
function triples(total,cap){
 const T=[];for(let a=0;a<=cap;a++)for(let b=0;b<=cap;b++){let c=total-a-b;if(c>=0&&c<=cap)T.push([a,b,c]);}return T;
}
return cases.map(([p,e,S])=>{
 const mod=x=>(x%p+p)%p,k=e-1,r=p+e-2, M=triples(r,p-1), Delta=triples(k,k);
 const pow=(a,b)=>{let y=1;for(let t=0;t<b;t++)y=y*a%p;return y;};
 const desc=(a,b)=>{let y=1;for(let j=0;j<b;j++)y=y*(a-j)%p;return y;};
 const B=Array(M.length).fill(null);let rank=0;
 for(const v of S)for(const t of Delta){
  const w=M.map(m=>m.reduce((a,x,i)=>a*(x<t[i]?0:desc(x,t[i])*pow(v[i],x-t[i]))%p,1));
  for(let i=0;i<w.length;i++)if(w[i]){
   if(B[i]){const a=w[i];for(let j=i;j<w.length;j++)w[j]=mod(w[j]-a*B[i][j]);}
   else {let z=1;while(z*w[i]%p!==1)z++;B[i]=w.map(x=>x*z%p);rank++;break;}
  }
 }
 if(rank!==M.length)throw Error(JSON.stringify({p,e,rank,want:M.length}));
 return [p,e,S.length,rank];
});
})()
```

## Archive connections

- [Selmer higher-rank cancellation](https://github.com/eliottcassidy2000/math/commit/734898510756e5ef1665042910242e18b65afad6) suggested testing whether a nominally sufficient rank count can miss a shared global functional. A product of the normal derivatives witnesses that failure exactly.
- [Habiro after infinite base change](https://github.com/eliottcassidy2000/math/commit/9cd8d5c1bfb2a9df2b186a6abc7ec399e3ca16a3) motivates keeping the input ring distinct from the comparison ring. The three quinary counts concern three different input lattices despite identical Fourier tests.
- [The toric-needle frontier](https://github.com/eliottcassidy2000/math/commit/fd027f90ff88649c60b6290b0c09bb7036355fa4) suggested fixing the common direction before changing the transverse one, here exactly enough to build an optimal bank.

For other dimensions and intermediate indices, the normal-derivative model supplies a concrete interpolation problem rather than claiming universal attainment of a parameter-count lower bound.
