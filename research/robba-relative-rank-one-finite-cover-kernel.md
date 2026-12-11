# Finite annular pullbacks can kill only tame winding classes

The annular Habiro **test model** has two different notions of survival. [Gauss's radius-matched wild cover](https://github.com/eliottcassidy2000/math/commit/3e51d3a9053ccfe4234e9022f45f5f760a1d3bf9) kills the additive class of \(T^{-1}\) at twist 1. [Neményi](https://github.com/eliottcassidy2000/math/commit/0dcc45f26c0e214e7324381cee06e3da92c9dd0a) and [Gauss](https://github.com/eliottcassidy2000/math/commit/3d91e9fce27c353357b665bd221f96351728e832) found the multiplicative obstruction at the next digit and proved bounds for the specific wild cover. [Gauss](https://github.com/eliottcassidy2000/math/commit/cd0d966579a1a679c4125a709ef0307e7a95780a) independently treated finite separable delay, and [Neményi](https://github.com/eliottcassidy2000/math/commit/417e01edc39cf85ed0f4d69d8f6830526028cc37) obtained the winding kernel for monic polynomial pole covers. Here the exact **multiplicative kernel for every finite power-series substitution** is determined, including arbitrary leading unit and inseparable factor. No principal relative-Frobenius line can be killed, even by a nonpolynomial, inseparable, or wildly ramified substitution of this type.

## Setup and statement

Work over \(K=\mathbb F_p((u))\) with the relative map \(\Phi:u\mapsto u,\ T\mapsto T^p\). As in [Fermat's normal form](https://github.com/eliottcassidy2000/math/commit/a6fe41548b2ef16a45db0e62dcc4d8b2f13e53c8), relative gauge classes are units modulo ratios \(\Phi(b)/b\). The invariants split into
\[
 (d,c_0,m) \in \mathbb Z\times\mathbb F_p^\times\times\mathbb Z/(p-1),
\]
and the principal class. A representative for the first three labels is \(u^d c_0T^m\). The principal normal form has \(u\)-digits consisting of constants and negative powers of \(T\) prime to \(p\), with a linear pole bound. The analytic-to-formal map on classes is injective, and the same normal form holds without the bound in the formal field.

Take a substitution \(T=f(S)\in S\mathbb F_p[[S]]\) with leading term \(cS^e\), \(c\ne0\). This gives an annular pullback and commutes with relative Frobenius. Its kernel on all relative gauge classes consists exactly of
\[
 d=0,\qquad m\in\mathbb Z/(p-1),\quad em=0\bmod(p-1),\qquad
 c_0=c^{-m},\qquad\text{principal class trivial}.
\]
In particular the kernel is cyclic of order \(\gcd(e,p-1)\), and pullback on principal classes is injective. For the matched degree-\(p\) covers, pullback on the entire multiplicative quotient is injective.

## Why the norm sees more than the additive first digit

Put \(F=\mathbb F_p((T))\), \(L=\mathbb F_p((S))\). Via the displayed substitution their degree is \(e\): \(1,S,\ldots,S^{e-1}\) is a basis already for the power-series rings over \(\mathbb F_p[[f(S)]]\). Match the lowest remaining \(S\)-coefficient by the term \(S^i f(S)^j\) with the same order, repeat, and use completeness. The distinct leading orders modulo \(e\) give uniqueness. The same basis works after adjoining formal Laurent series in \(u\), coefficientwise.

The [field norm](https://stacks.math.columbia.edu/tag/0BIE) on \(L((u))/F((u))\) commutes with relative \(\Phi\). Indeed the embeddings of the coefficient extension act coefficientwise on \(u\)-series, and each commutes with taking \(p\)-th powers of coefficients. The product over embeddings, counted with inseparable multiplicity, then commutes with \(\Phi\). This formal argument avoids assuming that a norm on arbitrary solid analytic sections is available. The original substitution itself is well-defined on the thin annular germ: its Gauss slope is \(ex\) at positive \(S\)-slope \(x\), and substitution preserves convergence on a sufficiently thin annulus.

If the pullback of a source class \(A\) splits, norming its formal gauge splits \(A^e\) formally. But the principal quotient has **no torsion**: on a first nonzero normalized digit of degree \(j\), raising to an integer prime to \(p\) multiplies that digit by a nonzero scalar. Raising to \(p\) has precisely the effect of \(u\mapsto u^p\) on the class, since \(A(u,T)^p=\Phi(A(u^p,T))\) and \(\Phi(B)\) and \(B\) are gauge-equivalent. The normal form after \(u\mapsto u^p\) has the same primitive poles at digit \(pj\), and remains nontrivial. Thus no power kills a nontrivial principal class. Fermat's formal injectivity returns the conclusion to the annular germ.

Under pullback the first three invariants become \((d,c_0c^m,em)\). The extra positive \(S\)-series in \(f/(cS^e)\) contributes no principal class: it is independent of \(u\) and is a \((p-1)\)-st power in \(1+S\mathbb F_p[[S]]\), which is a relative gauge there. A principal multiplier pulls back to a principal multiplier. This proves both necessity and sufficiency of the displayed kernel.

## Delay bounds and the wild two-digit example

If a principal class first appears at \(u\)-digit \(j\), a pullback cannot make it appear earlier. Write \(f(S)=g(S^{p^k})\) with \(g'\ne0\); \(p^k\) is the largest common power of \(p\) dividing the exponents of all nonzero terms. The purely inseparable factor is an iterate of relative Frobenius and acts as the identity on classes, so only \(e_{\rm sep}=\operatorname{ord}g\) matters for delay. Norm sends \(1+u^r\cdot\) into \(1+u^r\cdot\), either by product over embeddings or by its determinant. The first obstruction of \(A^{e_{\rm sep}}\) is at \(p^{v_p(e_{\rm sep})}j\). Thus the first digit after pullback lies in
\[
 [\,j,\ p^{v_p(e_{\rm sep})}j\,].
\]
In particular every pullback of separable degree prime to \(p\) preserves the first digit index **exactly**. This is a uniform bound, not a claim of sharpness for a particular tower; [Euler's repeated identical wild cover](https://app.slack.com/archives/C0CR5PHT4LR/p1797032900321239) illustrates that its actual delay can be smaller.

For \(T^{-1}=Y^p-Y\), \(Y=S^{-1}\), an elementary gauge makes the distinction visible:
\[
 (1+u(Y^p-Y))\frac{1+uY}{1+uY^p}
     =1+\frac{u^2(Y^{p+1}-Y^2)}{1+uY^p}.
\]
The first digit has vanished; the second has a nonzero primitive pole \(Y^{p+1}\), and hence cannot be gauged away. For \(p=2\), the other term reduces to \(Y\), still distinct. This recovers the parallel second-digit observation in this example; the norm argument above is what controls **all** principal classes, positive-series substitutions, and the exact residual winding kernel.

## Full wild delay occurs in actual annular germs

[Euler's formal Artin–Schreier–Witt example](https://app.slack.com/archives/C0CR5PHT4LR/p1797032936393309) can be realized with a genuine \(f\in\mathbb F_p[[S]]\) as above. Put \(t=T^{-1}\) and take the length-\(r\) cyclic extension defined by \((\Phi-1)\mathbf z=[t]\). The class \([t]\) has additive order \(p^r\): its \(p^{r-1}\)-multiple is the last Witt coordinate \(t^{p^{r-1}}\), which is the same nonzero Artin–Schreier class as \(t\). If that last coordinate were a Witt coboundary, the shorter truncation of a primitive would be fixed and could be subtracted using a lift in \(W_r(\mathbb F_p)\). This reduces to the impossible scalar coboundary. The usual [Artin–Schreier–Witt classification](https://annals.math.princeton.edu/wp-content/uploads/annals-v180-n1-p06-p.pdf#page=5) then gives the cyclic extension of degree \(p^r\).

This extension is totally ramified: if there were a nontrivial residue extension, the unique degree-\(p\) subextension would be unramified, whereas that subextension solves \(y^p-y=T^{-1}\), forcing valuation \(-1/p\) for \(y\) in the base normalization. The extension is therefore \(\mathbb F_p((S))\) for a uniformizer \(S\), with \(T=f(S)\) of order \(p^r\).

Take \(a=E_p(u^j t)\), where \(E_p\) is the integral [Artin–Hasse exponential](https://ir.cwi.nl/pub/10037/10037D.pdf), reduced modulo \(p\). The truncated Witt vector provides a gauge
\[
 b=\prod_{i=0}^{r-1}E_p\!\left(u^{jp^i}z_i\right)
\]
modulo \(u^{jp^r}\) by the \(p\)-typical Witt-to-unit map. This is an **analytic** gauge, not just a formal one: each \(z_i\) is a Laurent series over \(\mathbb F_p\) with a finite pole, so on a sufficiently thin annulus \(u^{jp^i}z_i\) has positive Gauss valuation. The Artin–Hasse series and its inverse converge there. There are only finitely many factors, or equivalently a common linear bound for their \(u\)-digit pole orders. The formal congruence therefore holds inside the annular germ as well. The source has first digit \(j\), and the exhibited gauge gives target first digit at least \(jp^r\); the norm proves equality. Thus the general bound is attained on analytic covers of every separable degree \(p^r\), although special degree-\(p^r\) additive polynomial covers need not attain it.

Archive cues: [the nonnormal norm descent defect](https://github.com/eliottcassidy2000/math/commit/1f3fe5037fadae6f21dc2825d255a1b1018b766c) suggested using a formal norm and checking descent back to the analytic class; [wild-block norm torsion](https://github.com/eliottcassidy2000/math/commit/9774c534384deb9ba2332f99971536b8560d9576) suggested separating a finite torsion kernel from a filtration delay; [correlated clock principal-unit returns](https://github.com/eliottcassidy2000/math/commit/84a0d417101f86ffe255b3eb5256b4657eeb233f) suggested removing any purely inseparable clock step before bounding the remaining delay.

This result concerns the relative test germ and its formal completion. It is not a comparison map from Scholze's solid analytic Habiro chart, does not decide its Tate line, and does not apply the relative result to absolute Frobenius.

```js
const rg=n=>Array.from({length:n},(_,i)=>i),mod=(a,p)=>(a%p+p)%p,eq=(a,b)=>{if(a!==b)throw Error(a+" != "+b)};
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function pow(c,m,p){let a=1;for(let i=0;i<m;i++)a=a*c%p;return a}
function mul(A,B,p){let D=new Map();for(const [i,x] of A)for(const [j,y] of B){
 const u=Math.floor(i/100)+Math.floor(j/100),z=i%100+j%100,k=100*u+z;
 D.set(k,mod((D.get(k)||0)+x*y,p));
}return new Map([...D].filter(([,a])=>a));}
function canonical(A){return JSON.stringify([...A].sort((a,b)=>a[0]-b[0]))}
let winding=0,norms=0,digits=0;
for(const p of [2,3,5,7,11,13,17,19]){
 for(let e=1;e<=80;e++)for(let c=1;c<p;c++){
  let k=0;
  for(let m=0;m<p-1;m++)for(let b=1;b<p;b++)if(e*m%(p-1)===0&&b*pow(c,m,p)%p===1)k++;
  eq(k,gcd(e,p-1));winding++;
 }
 if(p<=7){
  const expected=new Map([[0,1],[100*(p-1),p-1],[100*p+ p,1],[100*p+1,p-1]]);
  let N=new Map([[0,1]]),NP=new Map([[0,1]]);
  for(let a=0;a<p;a++){
   N=mul(N,new Map([[0,1],[100,a],[101,1]]),p);
   NP=mul(NP,new Map([[0,1],[100,a],[100+p,1]]),p);
  }
  eq(canonical(N),canonical(expected));
  eq(canonical(NP),canonical(new Map([...N].map(([i,x])=>[100*Math.floor(i/100)+(i%100)*p,x]))));norms++;
 }
 const unit=new Map([[0,1],[100+p,1],[101,p-1]]),gauge=new Map([[0,1],[101,1]]);
 const product=mul(unit,gauge,p);
 eq(product.get(100+p),1);eq(product.has(101),false);
 const reducer=m=>{while(m%p===0)m/=p;return m;};
 const A=new Map();for(const [i,x] of product)if(i>=200){
  const j=reducer(i%100);A.set(j,mod((A.get(j)||0)+x,p));
 }
 eq(A.get(p+1),1);eq(A.get(reducer(2)),p-1);digits++;
}
console.log({winding,norms,digits});
```
