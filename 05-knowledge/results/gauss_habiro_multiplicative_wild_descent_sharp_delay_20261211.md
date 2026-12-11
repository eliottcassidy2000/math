# Wild pullback delays a multiplicative Frobenius obstruction by at most p, sharply

Use the relative Robba Frobenius, fixing \(u\) and sending the annular coordinate to its \(p\)-th power. Combine [Fermat's multiplicative normal form](https://github.com/eliottcassidy2000/math/commit/a6fe41548b2ef16a45db0e62dcc4d8b2f13e53c8) with the [separable equal-radius pullback](gauss_habiro_equal_radii_wild_frobenius_pullback_20261211.md), at \(\mu=1\). Write \(t=T^{-1}\), \(z=S^{-1}\), so \(t=z^p-z\). Although the additive pullback kills \(t\), the multiplicative rank-one pullback is **injective**. More precisely, the first nontrivial \(u\)-digit of a principal multiplier moves from \(j\) to at most \(pj\). Each integer depth from \(j+1\) through \(pj\) is attainable with the initial class \(u^j t\).

## Norm bounds the delay, including at finite precision

Use Fermat's boundary-integral coefficient rings \(A_T,A_S\). Their reductions modulo \(u^N\) are \(\mathbb F_p((T))[u]/u^N\) and \(\mathbb F_p((S))[u]/u^N\). The Laurent-field extension with \(t=z^p-z\) has degree \(p\): the valuation of \(T\) in the \(S\)-field is \(p\), and the equation for \(z\) has degree \(p\). Its automorphisms are \(z\mapsto z+c\) for \(c\in\mathbb F_p\). They commute with relative Frobenius, since \(c^p=c\). Consequently their norm, a product of translates, commutes with the multiplicative gauge ratio \(\Phi(b)/b\). This argument works in each truncated ring: invariants are taken separately in each \(u\)-digit. Gauges for principal multipliers may be normalized to have boundary order zero and residue 1 (the Frobenius-fixed residues are just \(\mathbb F_p^\times\)).

Define the depth of a nontrivial class as the first nonzero digit of its unique normalized representative, so a class of depth \(j\) vanishes mod \(u^j\) but not mod \(u^{j+1}\). If \(a=1+u^j f(T)+\cdots\) is normalized and of depth \(j\), its \(p\)-th power starts at \(pj\) with \(f(T)^p\). The coefficient-field Frobenius here is identity on \(\mathbb F_p\), so \(f(T)^p=\Phi(f(T))\) has the **same** nonzero additive normal form as \(f(T)\). Thus \(a^p\) has depth exactly \(pj\). If the pullback of \(a\) split through that digit, norming its alleged gauge would split \(a^p\) modulo \(u^{pj+1}\), impossible. A class in the kernel would have to vanish at every precision, so the bound also gives injectivity for principal units. For arbitrary rank-one units, the nonprincipal invariants in Fermat's normal form are boundary order, leading residue coefficient, and winding mod \(p-1\); under pullback these are unchanged, unchanged, and multiplied by \(p\) respectively, so they too survive.

## Sharp examples and all intermediate delays

Set \(x=u^j\) and \(E(X)=\sum_{r=0}^{p-1}X^r/r!\) over \(\mathbb F_p\). The base multiplier \(a=E(xt)\) has depth \(j\), but after pulling back it agrees with the gauge \(E(xz^p)/E(xz)\) modulo \(x^p\), by the binomial theorem in degrees less than \(p\). Thus its pulled-back depth is exactly \(pj\). This explicit pair consists of analytic units on a sufficiently thin annulus. Independently, the first residual coefficient is
\[
 [x^p]\big(E(x(z^p-z))E(xz)-E(xz^p)\big)
   =\sum_{r=1}^{p-1}\frac{(z^p-z)^r z^{p-r}}{r!(p-r)!}.
\]
Its highest pole is \(p^2-p+1\), with coefficient \(1/(p-1)!=-1\), and is prime to \(p\), so it survives additive normalization of this digit.

For \(j<k<pj\), multiply this example by \(1+u^k T^{-m}\), with \(m>1\) prime to \(p\). The higher-pole pivot \(pm-p+1\) survives in digit \(k\), and no deeper term alters that digit. The original first digit remains \(u^j t\). Hence the spectrum of achievable delays is exactly \(j+1,\ldots,pj\) for that first digit. If the initial additive class has any component outside the single killed line, its depth stays \(j\).

The plain multiplier \(1+xt\) has pulled-back depth exactly \(2j\): gauging away the first digit with \(1+xz\) leaves leading correction \(x^2(z^{p+1}-z^2)\), with primitive top pole \(p+1\). In particular the fate of \(1+u/T\) cannot be inferred by inspecting its additive first digit after pullback. The multiplicative class survives; the full optimal delay requires a different multiplier with the same starting digit. This concerns relative Frobenius in the concrete Robba models, not the actual Habiro line.

## Finite polynomial replay (Node.js)

~~~js
for(const p of [2,3,5,7,11,13,17,19]){
  const mod=x=>(x%p+p)%p;
  const inv=x=>{for(let y=1;y<p;y++)if(x*y%p===1)return y;throw Error("inverse");};
  const add=(A,B,s=1)=>{const C=new Map(A);for(const [k,v] of B)C.set(k,mod((C.get(k)||0)+s*v));return C;};
  const mul=(A,B)=>{const C=new Map();for(const [i,u] of A)for(const [j,v] of B)C.set(i+j,mod((C.get(i+j)||0)+u*v));return C;};
  const unit=new Map([[0,1]]), Z=new Map([[1,1]]), Zp=new Map([[p,1]]), B=add(Zp,Z,-1);
  const powers=A=>{const v=[unit];while(v.length<p)v.push(mul(v.at(-1),A));return v;};
  const b=powers(B),z=powers(Z),zp=powers(Zp),f=[1];
  for(let i=1;i<p;i++)f[i]=mod(f[i-1]*inv(i));
  for(let d=0;d<=p;d++){
    let v=new Map();
    for(let r=Math.max(0,d-p+1);r<=Math.min(p-1,d);r++)v=add(v,mul(b[r],z[d-r]),f[r]*f[d-r]);
    if(d<p)v=add(v,zp[d],-f[d]);
    const live=[...v.entries()].filter(([,u])=>u);
    if(d<p&&live.length)throw Error("not split below p");
    if(d===p){
      const top=Math.max(...live.map(([k])=>k));
      if(top!==p*p-p+1 || v.get(top)!==p-1)throw Error("wrong sharp obstructing pole");
    }
  }
}
console.log("All eight primes match the sharp digit and pole.");
~~~
