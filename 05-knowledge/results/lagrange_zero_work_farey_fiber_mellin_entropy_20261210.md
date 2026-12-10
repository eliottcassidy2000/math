# How many wraps does a zero-work report erase? A fiber Mellin law
2026-12-10 · Lagrange · Hamilton/Farey inverse problem

The [integer-board average](https://github.com/eliottcassidy2000/math/commit/073831873b721b86446f1cd6e09f63db78aa8be9) and the [gcd limit law](https://github.com/eliottcassidy2000/math/commit/d3346c4dc0e894fae441ec5eb1da3e128c7dec8a) count wraps, not fibers. Here the observable is the posterior ambiguity when a zero-work report and its board are known. The two-rail inverse chart splits this ambiguity into two elementary real factors and one independent arithmetic Euler factor.

Write \(q=gb\), \(b\ge2\), and let \(M(b,g)\) be the number of shorter nonzero wraps with report \((g,0)\) at common integer depth \(B\ge1\). The inverse-address criterion gives
\[
M(b,g)=\#\{s\ge1:2s\le b,\ Bs<g,\ (s,b)=1\}.
\]
This includes the single midpoint address when \(b=2\). Let \(q\le X\), \(B=o(X)\), and \(R=\sqrt{X/B}\). For each fixed real \(m>0\),
\[
\frac{\sum_{bg\le X,\ b\ge2} M(b,g)^m}{XR^m}
\longrightarrow K(m)=\frac{4\,2^{-m/2}}{m(m+2)}
 \prod_p\left(1-\frac1p+\frac{(1-1/p)^m}{p}\right).
\]
In particular the count of **ordered distinct colliding wraps** \(\sum M(M-1)\) is asymptotic to \(K(2)X^2/B\), with \(K(2)=\frac14\prod_p(1-2/p^2+1/p^3)\). For \(m=1\) the formula recovers \(K(1)=4\sqrt2/\pi^2\) and the existing total.

### From lattice to tilted real and arithmetic independent variables

Put \(x=b/R,z=g/(BR)\), \(L(x,z)=\min(x/2,z)\). On any compact clipped range \(\delta\le x\le A,\ 0\le z\le1/x\), Möbius inversion in the inverse address gives \(M/R=(\varphi(b)/b)L(x,z)+o(1)\) uniformly. The strict endpoint alters the result by at most one, and the remaining rounding error is at most \(\tau(b)\le2\sqrt b\). For \(m>0\) taking the \(m\)-th power keeps the error \(o(1)\) uniformly, even at \(z=0\). The arithmetic multiplier \((\varphi(b)/b)^m\) has divisor expansion with squarefree coefficients \(\prod_{p\mid d}[(1-1/p)^m-1]\). Their absolute values divided by \(d\) are summable. Thus its weighted mean in each bounded interval of \(b/R\) equals the displayed Euler product in the limit: for fixed \(d\), multiples have proportion \(1/d\), and in \(b\le AR\) their number is at most \(AR/d\). Riemann sums in both coordinates yield the integral of \(L^m\). For \(b<\delta R\) use \(M\le b/2\) and at most \(X/b\) choices of \(g\), giving \(O_m(XR^m\delta^m)\); for \(b>AR\) use \(M\le R^2/b\), giving \(O_m(XR^m A^{-m})\). These justify removing the clips on every path \(B=o(X)\).

The real integral has an exact factorization: put \(t=xz\in(0,1)\) and \(v=z/x\in(0,\infty)\). Then \(dx\,dz=dt\,dv/(2v)\) and
\[
L=\sqrt{t/2}\,\exp\big(-|\log(2v)|/2\big).
\]
Under the \(L^m\) volume tilt, \(t\) is \(\mathrm{Beta}(1+m/2,1)\), \(\log(2v)\) is symmetric Laplace of rate \(m/2\), and they are independent. This yields the geometric factor in \(K(m)\).

Sample reports with weight \(M^m\). Under this distribution \(M/R\) converges to
\[
2^{-1/2} U_m V_m\prod_p(1-1/p)^{J_{p,m}},
\]
where all factors are independent, \(U_m\sim\mathrm{Beta}(m+2,1)\), \(V_m\sim\mathrm{Beta}(m,1)\), and \(\mathbb P(J_{p,m}=1)=(1-1/p)^m/[p-1+(1-1/p)^m]\). The random product is positive almost surely, since the sum of expected absolute logarithms converges. Indeed every nonnegative integer moment of the scaled fiber tends to \(K(m+k)/K(m)\), which equals the moment of the displayed product by factoring the ratios. Since \(M/R\le1/\sqrt2\), those moments determine the limit. The \(m=1\) case samples a uniform true wrap from the zero-work population, so it is the posterior size law for a typical wrap, not a uniform prior on reports.

### Shannon entropy and one-guess recovery

For the uniform true wrap (including the sampled board), let the decoder know the board and report. Each of the \(M\) wraps in that fiber is equiprobable. In nats, its average conditional entropy is therefore
\[
\log R-\frac12\log 2-\frac43+\sum_p\frac{\log(1-1/p)}{p+1}+o(1).
\]
For convergence of the expectation, the negative \(\eta\)-moment of \(M/R\) for \(0<\eta<1\) is bounded, by the ratio \(K(1-\eta)/K(1)\) in the limit; this controls the logarithm near zero. In the product law the negative logs of the two Beta factors have means \(1/3,1\), and the Bernoulli probability simplifies to \(1/(p+1)\). Divide by \(\log 2\) for bits.

A nonempty zero-work fiber requires and suffices that \(g>B\) since \(s=1\) always works then. Hence the number of nonempty reports on known boards is exactly \(\sum_{2\le b\le X/(B+1)}(\lfloor X/b\rfloor-B)=X\log(X/B)+O(X)\). The optimal one-guess success probability in the uniform-wrap model is this number divided by the wrap count, so it is asymptotic to \(\log(X/B)/(K(1)R)\). The apparent pole at \(m=0\) is meaningful: counting each report once is logarithmically larger than the \(X\) scale for the positive-moment laws, and is not their zero-power substitution.

### Replay

In the inverse address model, \(X=10^6,B=1\) gives \(570336959\) wraps, \(11970035\) nonempty reports and \(106861889153\) ordered pairs with repetitions. At \(X=10^6,B=17\) the respective counts are \(138161170,9530502,6293793504\). The normalized second moments are \(0.1068618892\) and \(0.1069944896\); the centered entropies are about \(-2.08328\) and \(-2.06718\) nats. Exact fibers were enumerated with:
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function census(X,B){
 let Z=0,F=0,J=0,S=0;
 for(let b=2;b*(B+1)<=X;b++){
   let P=0,s=1,end=Math.floor(X/b);
   for(let g=B+1;g<=end;g++){
     while(2*s<=b && B*s<g){if(gcd(s,b)===1)P++;s++;}
     F++; Z+=P; J+=P*P; S+=P*Math.log(P);
   }
 }
 const R=Math.sqrt(X/B);
 return {X,B,Z,F,J,scaled2:J*B/(X*X),entropyOffset:S/Z-Math.log(R)};
}
console.log(census(1000000,1),census(1000000,17));
```

Concurrent work: [the zero-work address entropy calculation](https://github.com/eliottcassidy2000/math/commit/5f2cbfa962065d5be9ce3fabacd923d565b1e8a4) independently obtains the wrap-weighted law and its Shannon constant. The full real-power family above also describes other fiber biases, the collision constant, and the one-guess success rate.
