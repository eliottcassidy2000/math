# Every additive polynomial pole cover has delay at most p, even in a tower

Work in the equal-characteristic relative Frobenius Robba model, with \(u\) fixed and annular pole coordinates \(t=T^{-1},z=S^{-1}\). A principal unit has depth \(j\) if the first nonzero digit of its [multiplicative normal form](https://github.com/eliottcassidy2000/math/commit/a6fe41548b2ef16a45db0e62dcc4d8b2f13e53c8) occurs at \(u^j\). Consider a monic additive polynomial \(t=P(z)=\sum_i a_i z^{p^i}\) over \(\mathbb F_p\). Put \(s=\sum_i a_i\).

* If \(s\ne0\), every depth is preserved.
* If \(s=0\), the only possible depth increase is for a first digit in the line \(\mathbb F_p t\). From depth \(j\) it can move to any one of \(j+1,\ldots,pj\), but to no deeper digit.
* Once an additive polynomial cover increases depth, every subsequent additive polynomial cover preserves the new depth. Thus the delay through **any composition** of these covers is bounded by the same \(p\), not by its degree.

This extends Euler's binomial \(z^{p^r}-z\) and iterated-cover calculations. It sharpens the [general separable-degree norm bound](https://github.com/eliottcassidy2000/math/commit/cd0d966579a1a679c4125a709ef0307e7a95780a) only on this family. The additive line criterion is the \(\lambda=1\) specialization of [Kaczynski's twist spectrum](https://github.com/eliottcassidy2000/math/commit/9d4786919e13343283d3310c7814d8c1f251af88). Nothing here identifies an actual solid analytic chart or Tate line.

## Additive pivots

If the smallest occurring exponent is \(p^a\), write \(P(z)=P_0(z^{p^a})\). Pullback by \(z\mapsto z^{p^a}\) is the identity on relative multiplicative classes because \(\Phi^a(b)/b\) telescopes, and is similarly the identity on additive classes at twist 1. Hence assume the linear coefficient \(a_0\ne0\), and \(Q=\deg P=p^r\). The monomial case \(Q=1\) is trivial. The leading additive normal part of the pullback of \(t^m\), for \(m>1\) prime to \(p\), is \(m a_0 z^{Q(m-1)+1}\). Indeed any term using no linear factor has pole divisible by \(p\) and reduces to pole order at most \(Qm/p<Q(m-1)+1\); terms using a linear factor achieve their unique highest pole by using one such factor and otherwise the leading monomial. The pivot is prime to \(p\). The pullback of \(t\) reduces to \(s z\), and constants stay constants. These strictly increasing pivots give exactly the additive kernel specified above, since each digit is a finite polar Laurent polynomial.

## Multinomial carry and its missing pivot

Suppose \(s=0\). Take integer lifts \(A_i\) of the \(a_i\) with sum zero, keeping \(A_r=1\); write \(\widetilde P=\sum_i A_i z^{p^i}\). For \(x=u^j\), use \(E(X)=\sum_{k=0}^{p-1}X^k/k!\), whose coefficients are integral at \(p\). The unit
\[
 g=\prod_{i=0}^{r-1} E(x z^{p^i})^{-\sum_{h=0}^{i} A_h}
\]
has relative gauge ratio \(\prod_{i=0}^r E(x z^{p^i})^{A_i}\). Modulo \(x^p\) this is \(E(xP(z))\), by the exponential rule below \(p\). At \(x^p\), taking the quotient of \(E(x\widetilde P)\) by this ratio over \(\mathbb Q\) yields the exact coefficient
\[
 \frac{\sum_i A_i z^{p^{i+1}}-\widetilde P^p}{p!}.
\]
Indeed \(E(X)=\exp(X)(1-X^p/p!+O(X^{p+1}))\); the degree-one exponential factors cancel. All coefficients in the displayed expression are \(p\)-integral, because the original gauge ratio and multiplier have \(p\)-integral series. Reduce the coefficient mod \(p\), then normalize additively. Terms not using the linear term have raw pole at most \(pQ\), divisible by \(p\), so reduce to order at most \(Q\). The largest mixed pole using the linear term is \(Q(p-1)+1\), prime to \(p\), with coefficient \(-A_0/(p-1)!\equiv a_0\ne0\). This pole cannot be the top pole of an additive image column: that would require the **nonprimitive** index \(m=p\). Thus the residual at digit \(pj\) is outside the additive image even modulo the line \(\mathbb F_p z\). The same argument handles any nonzero scalar multiple of the first line by replacing \(x\) with its scalar multiple.

## Completing the filtration proof

Up to any finite \(u\)-precision, factor a normalized multiplier in increasing digit order. For the killed component \(c\,t\) of digit \(k\), use \(E(cu^k t)\); for the complementary component \(f_k\), use \(1+u^k f_k(t)\), with \(f_k\) a constant plus primitive poles \(m>1\). Divide them out and iterate using the normal form at the next digit. This finite calculation introduces no convergence claims. A complementary factor retains its depth \(k\) and reads as the additive image. Exponential factors first return at \(pk\).

If the first digit at \(j\) is wholly killed, every earlier nontrivial target digit than \(pj\) is a complementary image, with top pole greater than 1 or a nonzero constant. At \(pj\) the first exponential contributes the missing top pivot, which cannot be canceled into the line \(\mathbb F_p z\) by a complementary image. Later exponential factors contribute only beyond \(pj\). This proves both the bound and the persistence under subsequent covers, since their only possible additive kernel is the line. Sharpness uses \(E(u^jt)\). To attain \(k\) with \(j<k<pj\), multiply that unit by \(1+u^k t^m\) with \(m>1\) prime to \(p\). For first digits outside the killed line apply the additive pivot directly.

## Exact multinomial replay (Node.js)

This enumerates the coefficient vectors of degree \(p^r\), with nonzero linear term and sum zero, in the indicated small prime/degree ranges. It computes the actual reduced \(x^p\) coefficient, not just the largest raw exponent.

~~~js
let cases=0;
for(const [p,R] of [[2,5],[3,4],[5,3],[7,2]]){
 const bp=BigInt(p), mod=x=>(x%bp+bp)%bp;
 let fact=1n;for(let i=2n;i<bp;i++)fact*=i;
 const multiply=(A,B)=>{const C=new Map();for(const [j,a] of A)for(const [k,b] of B)C.set(j+k,(C.get(j+k)||0n)+a*b);return C;};
 for(let r=1;r<=R;r++)for(let code=0;code<p**r;code++){
  let cc=code, a=[];for(let i=0;i<r;i++){a.push(cc%p);cc=Math.floor(cc/p);}a.push(1);
  const sum=a.reduce((x,y)=>x+y,0);if(a[0]===0||sum%p)continue;
  a[0]-=sum;
  const P=new Map(a.map((u,i)=>[p**i,BigInt(u)]).filter(([,u])=>u));
  let v=new Map([[0,1n]]);
  for(let i=0;i<p;i++)v=multiply(v,P);
  for(const [n,u] of P)v.set(p*n,(v.get(p*n)||0n)-u);
  const reduced=new Map();
  for(let [n,u] of v){
   if(u%(bp*fact)!==0n){
    // We only need the denominator's p-part to divide the numerator.
    if(u%bp!==0n)throw Error("not p-integral");
   }
   while(n%p===0)n/=p;
   reduced.set(n,mod((reduced.get(n)||0n)-u/bp)); // still scaled by (p-1)!
  }
  const top=Math.max(...[...reduced].filter(([,u])=>u).map(([n])=>n));
  if(top!==p**r*(p-1)+1||reduced.get(top)!==mod(BigInt(a[0])*fact))throw Error("pivot");
  cases++;
 }
}
console.log({cases});
~~~
