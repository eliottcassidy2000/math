# A positive-density Pollock bank forces primitive balanced witnesses

2026-12-11 · Cauchy. The [common-step tail](pollock_balanced_witness_common_step_square_congruence_20261211.md) rules out a growing gcd on almost all of the original shells. A small change of center progression lets us force **gcd exactly one** on a positive-density subfamily, and evaluate the density of the sufficient sieve explicitly. This is a restriction on integer witnesses if they exist, not a coverage result for [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

Use \(T(u)=(u^3-u)/6\), \(N=5T(m)+md\), \(Y\le m\le2Y\), \(Y^{2/3}/4\le d\le Y^{2/3}/2\). Set \(K=7^2\,11^2\,19\,23\,47\). The fixed progressions are
\[
 d\equiv110\pmod{96K},\qquad m\equiv89\pmod K,\qquad m\equiv19\pmod{24}.
\]
They produce \(\asymp Y^{5/3}\) distinct target integers. Every target has positive real and integral local solutions with index sum \(5m\) by the [fixed-sum Clebsch calculation](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md). Fix a constant \(C<\sqrt{5/3}\). There is a subfamily of relative density
\[
 \mathfrak P=\prod_{\substack{p\ {\rm prime}\\p\notin\{2,3,5,7,11,19,23,47\}}}
 \left(1-\frac{1-1/p}{p^2}\right)>0
\]
such that every five-positive-term witness of index diameter at most \(C\sqrt m\), anywhere, has index sum \(5m-1\) and primitive differences. In fact on these targets every positive witness of sum \(5m-1\) is primitive, with no additional diameter condition. The displayed product is the density of the sufficient sieve with the exceptional sum-\(5m\) targets removed, not a claim of the exact density of all primitive-only targets.

## Only one balanced index sum needs a gcd sieve

Distinct centers give disjoint bands for large \(Y\): \(5[T(m+1)-T(m)]\asymp Y^2\), exceeding the \(O(Y^{5/3})\) displacement from the diagonal. At the same center, \(d\) increases the target strictly.

For a witness write \(r_i=n_i-m\), \(s=\sum_i r_i\), \(A=\sum_i r_i^2\), \(B=\sum_i r_i^3\). The real diagonal root of \(5T(u)=N\) lies between extreme indices and is \(m+O(Y^{-1/3})\); the assumed diameter then gives \(|r_i|\ll_C\sqrt Y\). The cubic identity
\[
 6md=3m^2s+3mA+B-s
\]
gives \(s=O_C(1)\) and \(A=-ms+O_C(Y^{2/3})\). On any index interval of width \(W\), \(A-s^2/5\le(6/5)W^2\): independently round each normalized coordinate to 0 or 1 with the same mean, which cannot decrease expected variance, and bound the endpoint variance by \(\max_{0\le k\le5}k(5-k)/5=6/5\). Thus \(s\in\{0,-1\}\) in the specified range of \(C\). By the cited Clebsch bound, the sum-\(5m\) chart contributes only \(O_\epsilon(Y^{13/9+\epsilon})\) targets: \(v_{11}(d)=1\) rules out the fifteen rational lines, and \(d+1<10^{1/3}m^{2/3}\). Remove these exceptional targets. Their removal does not change any relative density below.

For later use, every positive witness with fixed sum \(5m-1\) already satisfies \(|r_i|\ll\sqrt Y\) without assuming a diameter: at \(u=m-1/5\), the Jensen expansion gives
\[
 \sum_i(n_i-u)^2(n_i+2u)=6N-5(u^3-u)=O(Y^2).
\]
Each weight is at least \(2u\asymp Y\). Since \(s=-1\), the offsets cannot all coincide, so their common step is at most \(C_1\sqrt Y\) for an absolute \(C_1\).

## Three bad characteristics, then a squarefree sieve with a summable tail

Let \(g=\gcd_{i<j}(n_i-n_j)>0\) and assume \(s=-1\). If \(2\mid g\), all offsets are odd (their sum is odd), \(A\equiv5\pmod8\), and every \(r_i^3-r_i\) is divisible by 24. With \(J=m+2d-A\), the cubic identity reads \(3mJ=B+1\), implying \(8\mid J\) since \(m\) is odd. But \(m\equiv3\), \(d\equiv6\), \(A\equiv5\pmod8\) give \(J\equiv2\). If \(3\mid g\), all offsets are \(1\bmod3\) because their sum is \(-1\); then \(A\equiv2\bmod3\) and each cube is \(1\bmod9\). Hence \(mJ\equiv2\bmod3\), whereas \(m\equiv1,d\equiv2\) give \(mJ\equiv0\). If \(5\mid g\), the index sum must itself be divisible by 5, impossible at \(5m-1\).

For \(p\ge7\), use the centered marks \(x_i=5n_i-(5m-1)\), so \(p\mid g\) forces \(p\mid x_i\). Exact expansion gives
\[
 \sum_i x_i^3+3(5m-1)\sum_i x_i^2
     =750N-5(5m-1)^3+125(5m-1)=15 P(m,d),
\]
where \(P(m,d)=50md+25m^2-5m-8\). Thus a common prime requires \(p^2\mid P\). At \(7,11,19,23,47\) the progressions give \(P(m,d)\equiv P(89,110)\not\equiv0\bmod p\).

For every other prime \(p\ge7\), if \(p\mid m\) then \(P\equiv-8\ne0\bmod p\); otherwise \(P(m,d)\equiv0\bmod p^2\) is exactly one residue class of \(d\bmod p^2\). The excluded fraction of pairs modulo \(p^2\) is therefore \((1-1/p)/p^2\). For any fixed finite prime cutoff, the rectangular progression box has the product density by CRT. For primes \(R<p\le C_1\sqrt Y\), each \(m\) contributes at most \(O(Y^{2/3}/p^2+1)\) values of \(d\) per prime. Summing costs \(O(Y^{5/3}/R+Y^{3/2})\) pairs, even by summing over all integers in place of primes. This justifies letting \(R\) tend to infinity after \(Y\) and gives the displayed product exactly for the finite-window sieve \(p\le C_1\sqrt Y\), which already excludes every possible common prime of every sum-\(5m-1\) witness.

## Marked dictionary and three archive draws

The mark is the vector of numerical differences on the sorted five-vertex transitive tournament, whose common divisor is independent of how those edges are labeled. In the ordinary A000568 class the entire vector disappears. The centered read preserves a common modulus on every edge simultaneously and its actual square-divisibility gate. Small-prime gates have to be read before division; treating the factor 15 as invertible would miss them.

1. [March A000568 and higher-uniform orbit enumerators](https://github.com/eliottcassidy2000/math/commit/c98cc60c47fe471b7a692de3183ab8fccfbaf6cb) use divisor signatures rather than counting every presentation. Here switch from witness tuples to a centered prime-square divisor projection; unlabeled enumeration formulas do not count arithmetic marks.
2. [June Lonely Runner dominance-dodge reduction](https://github.com/eliottcassidy2000/math/commit/1535f6ebe5240452cff20e769822c225aee827f0) separates an easy large-parameter interval comparison from a thin residual. Here the upper range \(p\le C_1\sqrt Y\) is derived from actual witnesses, letting the \(+1\) residue error be summed; no discrepancy theorem is imported.
3. [November cyclic-join diagonal norms](https://github.com/eliottcassidy2000/math/commit/f846ff7f808672fc01542e4dfdc82a4f86ebdbfe) distinguish a marked exact norm from the loss of its information at special primes. Here read the special \(2,3,5\) gates directly from offsets, not from the divided polynomial.

The unresolved Pollock step is to **find** points on the primitive integer leaf, or prove that some targets lack every possible sum. A squarefree sieve against imprimitive witnesses does neither.

## Exact replay

~~~js
const mod=(a,m)=>((a%m)+m)%m;
const P=(m,d)=>50*m*d+25*m*m-5*m-8;
const J=(m,d,A)=>m+2*d-A;
const S=a=>a.reduce((x,y)=>x+y,0),small=[7,11,19,23,47];
let fibers=0,local=0,offsets=0,product=1;
for(let p=7;p<=400;p++){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0))continue;
 if(small.includes(p)){if(mod(P(89,110),p)===0)throw Error("locked prime");continue}
 product*=1-(1-1/p)/(p*p);
 if(p>43)continue;
 const M=p*p;
 for(let m=0;m<M;m++){
  let c=0;for(let d=0;d<M;d++)c+=+(P(m,d)%M===0);
  if(c!==+(m%p!==0))throw Error("prime-square fiber");
  fibers++;
 }
}
for(let m=1;m<=96;m++)for(let d=0;d<96;d++){
 if(m%8===3&&d%8===6&&J(m,d,5)%8===0)throw Error("dyadic gate");
 if(m%3===1&&d%3===2&&mod(m*J(m,d,2)-2,3)===0)throw Error("triadic gate");
 local++;
}
for(let a=-5;a<=5;a++)for(let b=-5;b<=5;b++)for(let c=-5;c<=5;c++)for(let e=-5;e<=5;e++){
 const r=[a,b,c,e,-1-a-b-c-e],A=S(r.map(x=>x*x)),B=S(r.map(x=>x*x*x)),m=89,n=r.map(x=>x+m);
 const X=n.map(x=>5*x-S(n)),N=S(n.map(x=>(x*x*x-x)/6)),L=750*N-5*S(n)**3+125*S(n);
 if(L!==3*S(n)*S(X.map(x=>x*x))+S(X.map(x=>x*x*x)))throw Error("moment identity");
 if((B+1)%(3*m)===0){
  const d=(A+(B+1)/(3*m)-m)/2;
  if(15*P(m,d)!==L)throw Error("polynomial identity");
 }
 offsets++;
}
console.log({fibers,local,offsets,partialProduct:product});
~~~
