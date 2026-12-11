# Prime-pair truncation gives a uniform representation profile

**PROVED for the actual primes. The cofinite statement of [Erdős #32](https://conjectures.io/problems/erdos32-erdos-32) remains OPEN.** Let \(F\) be nondecreasing, tend to infinity, and satisfy \(F(X)\le\log X\) eventually. There are absolute \(c,\kappa,C>0\) and one \(A\subset\mathbb N\) with \(A(X)=O(F(X)\log X)\) having the following property. Put \(L=\log X\), \(F_0=F(X^{2/3})\), and let \(J\subset[X,2X]\cap\mathbb Z\) be any arithmetic progression of \(Y\) distinct terms and step \(q\) with
\[
 \frac q{\varphi(q)}\log(2+F_0)\le \kappa F_0 .
\]
Write \(r_A(n)=\#\{a\in A:n-a\in\mathbb P\}\). Then uniformly in \(J\), eventually,
\[
 \sum_{n\in J}2^{-r_A(n)}
 \ \le\ C\left(Y e^{-cF_0}+\frac{L}{F_0}\right). \tag{1}
\]
For a singleton use \(q=1\). In particular the number of terms remaining uncovered *after arbitrary deletion of at most \(s\) shifts from \(A\)* is at most \(2^s\) times the right side. The same upper bound applies to the number of terms with at most \(s\) representations. At \(F=(\log X)^\alpha\), \(0<\alpha<1\), the step condition holds for every \(q\le X\) eventually, by the standard \(q/\varphi(q)\ll\log\log(3q)\). Thus in sufficiently long windows all but an exponentially small proportion have \(\gg F_0\) distinct representations. The statement retains an absolute error floor \(O(L/F_0)\) at short windows.

[Gauss's local gap theorem](gauss_erdos32_prime_shift_linear_local_gap_20261211.md) and [Kaczynski's cluster theorem](kaczynski_erdos32_prime_shift_arbitrary_hole_clusters_20261211.md) give linear-scale gap or cluster bounds with a hit somewhere in each tested set, including robustness to deleting shifts. Here the output is a **pointwise multiplicity profile aggregated over a window**, uniform over its length, rather than a count of shifts that hit somewhere. The same stage geometry as in the [stopped first-moment theorem](erdos32_actual_primes_thin_shifts_uniform_local_holes_erdos_20261211.md) is used, but its absolute-gain cutoff is replaced by an adaptive cutoff at the current weighted scale.

## 1. Uniform moments for weighted residuals

Use shells \([N_j,N_{j+1})\), \(N_j=\lfloor\exp((5/4)^j)\rfloor\), \(L_j=\log N_j\), and the uniform shift reservoir \([M_j,2M_j)\) with \(M_j=\lfloor N_j/4\rfloor\). Write \(L=L_j\) within a shell. The [short-interval PNT of Huxley](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0015/PPN356556735_0015.pdf#page=173) gives \(b/L\le\Pr(n-a\in\mathbb P)\ll1/L\) with a fixed \(b>0\). We use the [interval-uniform upper sieve pair bound in Gauss's proof](gauss_erdos32_prime_shift_linear_local_gap_20261211.md) (compare [Gallagher on the tuple sieve bound](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DCE557AC8750333E68426FCEEC11858C/S0025579300016442a.pdf)):
\[
 \Pr(n-a,n'-a\in\mathbb P)\ll L^{-2}S(|n-n'|),\qquad
 S(d)=\prod_{\substack{p\mid d\\p>2}}(1+1/(p-2)).
\]
The reservoir has length comparable to \(N_j\); all tested prime values are above \(N_j/2\). For odd differences the event is empty. For even differences the local forbidden residue count is 1 or 2, so the sieve bound is uniform in the offset. An exact finite sieve diagonalization check is given below.

For every integer \(m\ge1\) and \(Y\ge1\),
\[
 \left(Y^{-1}\sum_{d\le Y}S(d)^m\right)^{1/m}\ll\log(2+m). \tag{2}
\]
Expand the positive squarefree divisor sum of \(S(d)^m\) and bound \(\#\{d\le Y:u\mid d\}\le Y/u\). The mean is at most \(\prod_{p>2}[1+(w_p^m-1)/p]\), \(w_p=1+1/(p-2)\). For \(p\le2m+3\) its \(m\)-th root is at most \(\prod w_p\ll\log(2+m)\) by Mertens. For \(p>2m+3\), \(w_p^m-1\ll m/p\), so the log of that part is \(O(1)\) by summing \(m/p^2\) over integers. This proves (2).

Let \(J=\{n_1,\ldots,n_Y\}\) be a shell progression of step \(q\). Put arbitrary weights \(0\le w_i\le1\) on its terms, \(W=\sum_i w_i>0\), and \(Z=\sum_i w_i\mathbf1_{n_i-a\in\mathbb P}\). Then
\[
 \mathbb E Z\ge bW/L,\qquad
 \mathbb E Z^2\ll W/L+\frac{W^2}{L^2}
  \frac{q}{\varphi(q)}\log(2+\log(Y/W)). \tag{3}
\]
For the off-diagonal terms use \(S(qd)\le S(q)S(d)\) and \(S(q)\ll q/\varphi(q)\), since the quotient of the corresponding prime factors is \(1+1/[p(p-2)]\). For each fixed \(i\), each \(d=|i-i'|>0\) occurs at most twice. Weighted Hölder, \(w_{i'}\le1\), and (2) bound
\[
 \sum_{i'\ne i} w_{i'} S(|i-i'|)
 \ll W^{1-1/m}(2Y)^{1/m}\log(2+m)
 \ll W\log(2+\log(Y/W))
\]
on taking \(m=\max(1,\lceil\log(Y/W)\rceil)\). Sum over \(i\) with weights \(w_i\). The diagonal is \(O(W/L)\), since \(\sum w_i^2\le W\). No distribution or structure of the weights is assumed.

## 2. Stop and truncate at the current weight

Draw \(k=\lceil L f\rceil\) independent shifts, \(f=F(M_j)\). For each target give weight \(2^{-r}\) after \(r\) hits so far. Then the current total weight \(W\) falls by \(D=Z/2\) in a step, where (3) holds conditionally on the history. Let \(Q=q/\varphi(q)\), and set
\[
 \delta=\max(e^{-c f},K L/(fY)),\qquad
 B=B_0\left(Q\log(2+f)+\frac{L}{\delta Y}\right).
\]
When \(\delta\ge1\) the target bound is automatic. Otherwise, while \(W\ge\delta Y\), one has \(\mathbb E D\ge b_1 W/L\) and \(\mathbb E D^2\ll (B/B_0)(W/L)^2\), since \(\log(Y/W)\le c f\). Fix \(B_0\) sufficiently large. Truncating at \(BW/L\) loses at most \(\mathbb E D^2/(BW/L)\le (b_1/2) W/L\) from the conditional expectation. Consequently
\[
 V_i=\min(1,D/(BW/L))
 \quad\text{has conditional mean at least } b_1/(2B).
\]
Once \(W<\delta Y\), define all further scores to be 1. They stay in \([0,1]\), with the same mean lower bound (enlarge \(B_0\) if needed). The stopped product \(\prod_i(1-V_i/2)\) has expectation at most \(\exp(-b_1 k/(4B))\).

On the bad event \(W_{\rm final}\ge\delta Y\) there are no padded scores. Since \(W_{\rm new}=W-D\), \(D/W\le\log(W/W_{\rm new})\). Thus \(\sum_i V_i\le (L/B)\log(1/\delta)\) by telescoping. The product on this event is at least \(2^{-(L/B)\log(1/\delta)}\). The bad probability is therefore at most
\[
 \exp\!\left(\frac{L}{B}\left((\log2)\log(1/\delta)-b_1 f/4\right)\right).
\]
Choose \(c\) small so the bracket is at most \(-b_1 f/8\). Choose \(K\) large and then \(\kappa\) small so \(B\le b_1 f/80\) when \(Q\log(2+f)\le\kappa f\): the term \(L/(\delta Y)\) is at most \(f/K\). Then the failure probability is at most \(e^{-10L}\). This proof charges the truncation scale to the *concentration exponent*, not to the accumulated multiplicative drift.

There are \(O(N_{j+1}^3)\) shell progressions and the duplicate-draw probability is \(O(k^2/M_j)=o(1)\). Thus one sequence passes all shell tests and has distinct shifts. Fix one per shell and take their union. The count is \(O(F(X)\log X)\) by geometric growth of the shell logarithms. Across at most one shell seam in \([X,2X]\), sum the two bounds: \(M_j\ge X^{2/3}\), \(L_j\ll\log X\), and \(f/\log(2+f)\) increases with \(f\). Adding shifts from other stages only decreases the final weighted sum. This proves (1), including the asserted robustness.

**Boundary.** Multiplicity control on most points of each progression still cannot exclude an isolated uncovered point. The error floor comes from the diagonal in (3) and the demand for a uniform all-windows statement. Removing that floor at subquadratic shift cost, or repairing its isolated survivors by arithmetic structure, remains open.

## Finite sieve check

For completeness the exact code uses \(f(d)=\nu(d)/d\), with \(\nu\) multiplicative on squarefree integers and \(\nu(p)\) the two-shift forbidden-class count, and \(h(d)=\prod_{p\mid d}(1/f(p)-1)\). With squarefree support \(d\le R\), first prescribe \(y_r=\mu(r)/(h(r)G)\), \(G=\sum_{r\le R}\mu^2(r)/h(r)\). Invert \(y_r=\sum_{r\mid d}f(d)\lambda_d\) to get \(\lambda_1=1\) and \(\sum_{d,e}\lambda_d\lambda_e f([d,e])=1/G\). The replay checks 60 exact quadratic identities and 4,140 residue counts. The analytic sieve input is separately sourced above.

~~~js
(function(){
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>b===0n?abs(a):gcd(b,a%b);
const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const s=b<0n?-1n:1n,g=gcd(a,b);return [s*a/g,s*b/g];};
const add=([a,b],[c,d])=>q(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>q(a*c,b*d);
const div=([a,b],[c,d])=>q(a*d,b*c);
const eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
const fac=n=>{const P=[];for(let p=2;p<=n;p++)if(n%p===0){P.push(p);n/=p;if(n%p===0)return null;}return P;};
let tests=0,crt=0;
for(let t=2;t<=40;t+=2)for(const R of [6,12,24]){
 const S=Array.from({length:R},(_,i)=>i+1).filter(n=>fac(n));
 function nu(n){return fac(n).reduce((u,p)=>u*(t%p===0?1:2),1);}
 const f=n=>q(nu(n),n), h=n=>fac(n).reduce((u,p)=>mul(u,q(p-nu(p),nu(p))),q(1));
 const mu=n=>(fac(n).length%2?-1:1), G=S.reduce((u,n)=>add(u,div(q(1),h(n))),q(0));
 const y=n=>div(q(mu(n)),mul(h(n),G));
 const lam=n=>div(S.reduce((u,r)=>r%n?u:add(u,mul(q(mu(r/n)),y(r))),q(0)),f(n));
 const L=new Map(S.map(n=>[n,lam(n)]));
 if(!eq(L.get(1),q(1)))throw Error("lambda1");
 let V=q(0);
 for(const d of S)for(const e of S){
   const m=d*e/Number(gcd(BigInt(d),BigInt(e)));
   V=add(V,mul(f(m),mul(L.get(d),L.get(e))));
   if(m<=60){let bad=0;for(let z=0;z<m;z++)bad+=fac(m).every(p=>z%p===0||(z+t)%p===0);if(bad!==nu(m))throw Error("CRT");crt++;}
 }
 if(!eq(V,div(q(1),G)))throw Error("quadratic");
 tests++;
}
if([tests,crt].join()!=="60,4140")throw Error("counts");
})();
~~~
