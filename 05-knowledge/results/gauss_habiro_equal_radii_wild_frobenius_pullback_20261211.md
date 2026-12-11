# Equal Habiro radii, different Frobenius transport

In [Fermat's relative-Frobenius Robba model](https://github.com/eliottcassidy2000/math/blob/0348bed745a82b5fe970e707856272759417762a/05-knowledge/results/fermat_analytic_habiro_robba_germ_and_frobenius_ray_cokernel_20261211.md), Frobenius is \(K\)-linear for \(K=\mathbb F_p((u))\) and sends \(T\) to \(T^p\). Write \(Q_\lambda=\operatorname{coker}(\Phi-\lambda)\), for a scalar \(\lambda\) of \(u\)-valuation zero. On the negative part the canonical basis addresses are \(E_m=[T^{-m}]\) for \(m\ge1\), \(p\nmid m\), with overconvergent coefficients. Reducing a pole with exponent \(mp^j\) to its address multiplies its coefficient by \(\lambda^j\). Keep the separate scalar summand for \(\lambda=1\).

Compare the two substitutions, with \(0\ne\mu\in\mathbb F_p\):
\[
 T=S^p,\qquad
 T=(S^{-p}-\mu S^{-1})^{-1}=\frac{S^p}{1-\mu S^{p-1}}.
\]
Both commute with relative Frobenius because their coefficients lie in \(\mathbb F_p\). Both have exactly \(w_x(T)=px\) for \(x=v(S)>0\); consequently they have **identical Gauss valuations for every forward Habiro product and every inverse test**. Indeed \(1-(1+T)^n=T^{p^{v_p(n)}}\) times an integral unit of valuation zero. The sharp inverse stage remains \(\delta<\epsilon/p\) in the common \(S\) coordinate. The second map is a separable degree-\(p\) annular covering: write \(Z=S^{-1}\), so \(Z^p-\mu Z=T^{-1}\). Its derivative is \(-\mu\), and all \(p\) roots have valuation \(-v(T)/p<0\), so the full finite étale preimage is in the claimed annulus. The first map is purely inseparable. For \(p>2\) two distinct nonzero choices of \(\mu\) also give two separable covers with identical tests.

**Exact pullback.** The monomial substitution acts on every negative address by \(\lambda E_m\), and is an isomorphism of \(Q_\lambda\). The separable substitution takes \(E_1\) to \((\lambda-\mu)E_1\), and its full kernel is zero unless \(\lambda=\mu\), in which case it is exactly \(K E_1\). The positive-series and constant conventions do not create a new kernel.

For \(m>1\) prime to \(p\), the pole expansion is
\[
 (S^{-p}-\mu S^{-1})^m
 =S^{-pm}-m\mu S^{-(pm-p+1)}+\text{terms of lower pole order}.
\]
After reducing along Frobenius rays, the first term lands at \(m\). The second pole \(e_m=pm-p+1\) is prime to \(p\) and strictly larger than \(m\). No lower term can move upward in pole order on reduction. Thus the top surviving coefficient is the unit \(-m\mu\) at \(e_m\), and the pivot orders are strictly increasing. This is enough for arbitrary overconvergent tails, not just finite lists: among the \(m>1\) with smallest coefficient valuation, choose the largest. Its top pivot is nonzero modulo the next valuation, and no other such input reaches it. Higher-valuation inputs cannot cancel it because the column coefficients have nonnegative valuation and the tails converge. The \(m=1\) column never touches that pole. Constants map identically.

**Which channels remain missing.** On the target negative-ray space, the cokernel of the separable pullback has canonical representatives supported on prime-to-\(p\) indices other than the pivots \(e_m\), with \(1\) removed as well if \(\lambda\ne\mu\). For finite expansions, eliminate pivots in descending order; the quotient representative and the coefficients removed are unique, modulo the already described kernel. For any overconvergent input, first do this for truncations. Elimination only lowers pole order and uses units on \(e_m>1\), so coefficients coming from an input tail of valuation at least \(cN-C\) keep that bound. The sole possible loss is a fixed \(v(\lambda-\mu)\) at the pivot \(1\) if that pivot is present. The truncations converge, with linear coefficient valuation in the remaining target exponent and in the eliminated source index, since \(e_m\) grows linearly with \(m\). This proves the same elimination on the Robba germ. The missing prime-to-\(p\) channels have ordinary index density \((p-1)^2/p^2\): there are \((p-1)/p\) allowed addresses and the pivots \(e_m\) have density \((p-1)/p^2\).

For comparison, \(T=S^e\) for any integer \(e=p^k e_0>0\), \(p\nmid e_0\), sends \(E_m\) to \(\lambda^k E_{e_0m}\) and is injective. Thus degree or boundary slope alone does not determine Frobenius survival. At \(\lambda=1\), the two test-indistinguishable covers with \(e=p,\mu=1\) respectively preserve and kill \(T^{-1}\). For \(p>2\) the two separable covers \(\mu=1\) and \(\mu\ne1\) also give opposite answers at \(\lambda=1\), so separability alone does not resolve it either.

This gives a concrete test of what a comparison must retain: the charged polar term in \(T^{-1}\), besides the radius data. It does not assert that one of these covers is a chart of Scholze's solid analytic construction, nor does it decide descent of its Tate line.

## Exact replay of the pivot law (Node.js)

~~~js
let checks=0;
for(const p of [2,3,5,7,11])for(let mu=1;mu<p;mu++)for(let lambda=1;lambda<p;lambda++){
  const P=BigInt(p), mod=x=>(x%P+P)%P;
  for(let m=1;m<=75;m++)if(m%p){
    const column=new Map(), M=BigInt(m);
    let choose=1n;
    for(let j=0;j<=m;j++){
      let n=p*m-(p-1)*j, a=mod(choose*(-BigInt(mu))**BigInt(j));
      while(n%p===0){n/=p;a=mod(a*BigInt(lambda));}
      column.set(n,mod(a+(column.get(n)||0n)));
      choose=choose*(M-BigInt(j))/BigInt(j+1);
    }
    const live=[...column.keys()].filter(n=>column.get(n)!==0n);
    if(m===1){
      if(column.get(1)!==mod(BigInt(lambda-mu))||live.some(n=>n!==1))throw Error("first address");
    } else {
      const peak=p*m-p+1;
      if(Math.max(...live)!==peak||column.get(peak)!==mod(-M*BigInt(mu)))throw Error("pivot");
    }
    checks++;
  }
}
console.log({checks});
~~~
