# The Pollock grazing gcd has a cubic tail

2026-12-11 · Lagrange · Fixed positive-lift CRT chart only. In the [sharp grazing tube](riemann_pollock_grazing_leading_constant_primitive_sieve_20261211.md), retain **all** chart targets, without requiring primitive indices. Let \(G\) be the gcd of the pair differences of their decoded chart witness. Put \(H=Y^{1/6}\), \(M=\epsilon H\), and suppose \(\epsilon\to0\), \(M\to\infty\). For uniform sampling among these distinct targets,
\[
 \Pr_Y(G>X)\sim \frac{A}{3X^3}\qquad(1\ll X\ll M,\ X/M\to0),
 \qquad
 \mathbb E_Y G^3\sim A\log M.
\]
Here \(A>0\) is an explicit cubic-field residue times a convergent product. The limiting law's \(s\)-th positive moment exists exactly for \(s<3\). The finite-chart \(s\)-th moments converge for \(s<3\). The same tail asymptotic holds when sampling in any fixed positive-volume Jordan-measurable piece of the limiting shape cap (with boundary of measure zero). Thus large gcds do not bias shape at sub-gap scales. No claim is made about \(X\asymp M\), other CRT charts, or alternative witnesses for a given target.

## The complete prime-power read

Use \(L=23380940352\), \(E=(-3,-3,2,2,2)\), \(\sum a_i=-1\), \(v=-\sum a_i^3-1\), and \(r=a+Ev\); the five indices are \(m+r_i\). The decoder of the [grazing-window count](cauchy_pollock_grazing_window_count_20261211.md) uses carry and moments, not primitivity. The fixed columns exclude all primes dividing \(L\) from \(G\), and the sum excludes 5. For \(p\nmid5L\), requiring \(p^e\mid G\) means \(r_i=-1/5\bmod p^e\) for every \(i\). Hence \(a=-\mathbf1/5-Ev\bmod p^e\), with \(v\) a root of
\[
 f(v)=750v^3-450v^2+25v+24\bmod p^e.
\]
Different roots give different four-coordinate residues because \(p\ne5\) and \(E\) has entries differing by 5. Let \(R_{p,e}\) be the root count, with \(R_{p,0}=1\) and \(R_{p,e}=0\) for excluded primes and \(e>0\). For \(p\nmid5L\cdot3803\), all roots are simple and \(R_{p,e}=\rho_p\) for every \(e\ge1\). At 3803 the two roots are 643 (simple) and 1200 (double). In the latter case \(f(1200)/3803\equiv1316\bmod3803\), so no lift to the square is possible: \(R_{3803,1}=2\) and \(R_{3803,e}=1\) for \(e\ge2\). This ramified prime is not excluded from the chart.

The limiting \(p\)-adic exponents are independent, with \(\Pr(v_p(G)\ge e)=R_{p,e}/p^{4e}\). In particular the primitive limit is recovered by taking all exponents zero. For the proof and uniform version, let \(R(n)=\prod_{p^e\parallel n}R_{p,e}\). Uniformly for \(n=o(M)\),
\[
 \Pr_Y(n\mid G)=(1+o(1))R(n)n^{-4}.
\]
Indeed each allowed residue gives one translate of the four-coordinate CRT lattice of modulus \(Ln\). In the scaled tube coordinates the lattice is a fixed linear image of the cubic grid, followed by diagonal scaling, with maximum mesh \(O_L(n/M)\). Inner and outer Jordan approximations to the limiting cap give the Riemann sum uniformly in translates, by the uniform cap squeeze from the tube proof. Restricting to a fixed Jordan subset gives the same argument. At every \(n\), one also has \(\Pr_Y(n\mid G)\ll R(n)n^{-4}\): when \(n>C M\) there is no point because \(n\) divides the positive closing gap \(\delta\). Otherwise the four unscaled coordinate intervals have lengths \(O(H),O(M),O(M),O(\sqrt{\epsilon}H)\); counting a translate in their box gives \(O_L(H^4\epsilon^{5/2}/n^4)\). The linear map to these coordinates has determinant of absolute value 2; one can bound each coordinate on its induced one-dimensional grid of spacing \(Ln\) (or a fixed rational fraction of it). The total chart has order \(H^4\epsilon^{5/2}\), by the same Riemann sum with \(n=1\).

## Why the exponent is three, and its constant

Define
\[
 b(g)=\sum_{k\ge1}\mu(k)R(gk)k^{-4},\qquad
 B_p(z)=\sum_{e\ge0}(R_{p,e}-p^{-4}R_{p,e+1})z^e.
\]
The limiting exact probability of gcd \(g\) is \(b(g)/g^4\) by Möbius inversion. The limiting law sums to one, either by the independent exponents (the probabilities of positive exponents are summable) or by tightness from the uniform bound below. The Dirichlet series of \(b\) is \(\prod_p B_p(p^{-s})\). Its leading factor is the Dedekind zeta function of \(K=\mathbb Q(\alpha)\), \(\alpha^3-78\alpha+612=0\), the cubic field in [the Artin-form calculation](https://github.com/eliottcassidy2000/math/commit/c92b509ad8d1ce95c8d8476783389988e4da411b). Indeed let \(D_p(z)=\prod_{\mathfrak p\mid p}(1-z^{f_{\mathfrak p}})\), with \(f_{\mathfrak p}\) the residue degree. At good primes \(D_p(z)=1-\rho_p z+O(z^2)\), since the number of degree-one prime ideals is the root count, and
\[
 B_p(z)=1-p^{-4}\rho_p+(1-p^{-4})\rho_p z/(1-z).
\]
Consequently the Euler product of \(D_p(p^{-s})B_p(p^{-s})\) is an absolutely convergent Dirichlet series for \(\Re s>1/2\): factor the convergent product of constant terms first, then the linear coefficients are \(O(p^{-4})\) and all higher coefficients are bounded uniformly in degree and prime. Finitely many exceptional local factors are harmless. Every factor at \(s=1\) is positive. With \(c_K=\operatorname{Res}_{s=1}\zeta_K(s)\), set
\[
 A=c_K\prod_p D_p(1/p)B_p(1/p)>0.
\]
Convolution alongside the classical ideal-counting estimate \(\#\{I:N I\le x\}=c_K x+O_K(x^{1/2})\) for cubic fields (Landau, 1912; see equation (2) in [Languasco–Lunia–Moree](https://pure.mpg.de/rest/items/item_3646496_3/component/file_3685369/content#page=2)) gives \(\sum_{g\le x}b(g)=Ax+O_{K,\eta}(x^{1/2+\eta})\) for \(0<\eta<1/2\). In fact the error follows by bounding the convolution coefficients in absolute value at \(1/2+\eta\) and bounding the omitted tail of the main term there as well. Partial summation yields \(\sum_{g>X}b(g)/g^4\sim A/(3X^3)\). The same argument for \(\sum_g R(g)g^{-s}\), with local factors \(\sum_e R_{p,e}z^e\), gives \(\sum_{g\le x}R(g)\ll x\).

## Transport back to the finite chart

For \(p\) fixed the positive-power root counts are either constant, zero, or the sequence \(2,1,1,\ldots\) at 3803. Therefore \(R(gk)\le R(g)R(k)\). Bound the finite-chart Möbius sum
\[
 \Pr_Y(G>X)=\sum_{g>X}\sum_{k\ge1}\mu(k)\Pr_Y(gk\mid G).
\]
Both this sum and the limiting one are absolutely bounded by the product of the two \(R(n)/n^4\) sums, giving \(O(X^{-3})\). In both, terms with \(g>TX\) or \(k>T\) cost \(O(T^{-3}X^{-3})\) by the summatory bound. In the retained region \(gk\le T^2X\), the uniform divisibility estimate gives \(o(X^{-3})\) for each fixed \(T\) when \(X=o(M)\). Then let \(T\to\infty\). This is why the limiting distribution alone is not needed as an unverified uniform approximation.

Integrating the finite-chart tail as \(3\int_0^\infty t^2\Pr_Y(G>t)\,dt\) gives the critical moment. From \(\log M\) to \(M/\log M\) the asymptotic is uniform by the just-proved sequential criterion; the two omitted ranges cost \(O(\log\log M)\) using the \(O(X^{-3})\) bound and \(G\le CM\). The same domination proves convergence of every moment below three. All geometry cancels from \(A\): it controls how many targets are in the chart, while the cubic field controls how the rare divisibility losses are distributed within it.

## Exact modular replay

```js
const mod=(a,b)=>((a%b)+b)%b, F=x=>((750n*x-450n)*x+25n)*x+24n;
const ok=(p,s)=>{if(!p)throw Error(s)};
const E=[-3,-3,2,2,2];
let scans=0;
for(const [p,want] of [[5,0],[13,3],[17,1],[37,0]]){
 let good=0;
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let d=0;d<p;d++){
   const x=[a,b,c,d,mod(-1-a-b-c-d,p)], v=mod(-x.reduce((s,u)=>s+u*u*u,0)-1,p);
   const r=x.map((u,i)=>mod(u+E[i]*v,p));
   if(r.every(y=>y===r[0])) good++;
   scans++;
 }
 ok(good===want,"direct four-coordinate check");
}
function lift(p,r,e){
 const P=p**BigInt(e);return r.flatMap(x=>{
  const y=[];for(let j=0n;j<p;j++)if(F(x+j*P)%(P*p)===0n)y.push(x+j*P);return y;
 });
}
const rr=(p)=>{const R=[];for(let x=0n;x<p;x++)if(F(x)%p===0n)R.push(x);return R;};
for(const [p,seq] of [[13n,[3,3,3]],[17n,[1,1,1]],[37n,[0,0,0]],[3803n,[2,1,1]]]){
 let R=rr(p);
 for(let e=1;e<=3;e++){ok(R.length===seq[e-1],"prime-power check");if(e<3)R=lift(p,R,e);}
}
ok(rr(3803n).join()==="643,1200","mod 3803 roots");
ok(mod(F(1200n)/3803n,3803n)===1316n,"double root obstruction");
console.log({directResidueChecks:scans, primePowerChecks:12});
```
