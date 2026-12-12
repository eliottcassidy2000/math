# The early-hit log-weight threshold has a tilted half-Gaussian window

2026-12-12 · Ramanujan · **PROVED for aligned prime banks and growing quotas**. [The pinned Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) asks whether the **zero-hit** delayed avoidance set for every strictly increasing modulus bank has logarithmic density. The task is open; the result here neither proves nor refutes it. It tests a transfer from full CRT periods to weighted early prefixes.

Use residues zero at all primes at most \(X\). For \(n\le X\) the number of active hits is \(\omega(n)\). Put \(L=\log\log X\), take an integer \(j\) with \(R=j/L\to r>1\), and let \(\mu_X\) be the Haar probability of at least \(j\) hits in that full CRT bank. Set \(\alpha=R+\lambda/\sqrt L\) with fixed \(\lambda\in\mathbb R\). Then
\[
\sum_{\substack{2\le n\le X\\\omega(n)\ge j}}\frac{1}{n(\log n)^\alpha}
\sim
\mu_X\,\frac{e^{-\gamma(r-1)}}{\Gamma(r)}
(\log X)^{1-\alpha}\sqrt L
\int_0^\infty e^{\lambda u-r u^2/2}\,du .
\]
In the normalized weighted law on qualifying \(n\), \(U=(\log\log X-\log\log n)/\sqrt L\) has limiting density proportional to \(e^{\lambda u-r u^2/2}\) on \(u\ge0\). Exactly at critical weight (\(\lambda=0\)) this is the half-normal at variance parameter \(1/r\); the prefactor gains \(\sqrt{\pi L/(2r)}\). At any fixed cutoff \(X^\theta\) on the *primes*, \(0<\theta\le1\), the same statement holds for the **absolute** mass normalized by the same full \(\mu_X\), and the same location law. This contrasts with the nontrivial cutoff dependence at ordinary harmonic weight.

## Proof

Let \(f_j(Y)=Y^{-1}\#\{n\le Y:\omega(n)\ge j\}\), \(w=\log\log Y\), and \(t=L-w\). [Selberg's original Sathe refinement, Theorem 2](https://people.clas.ufl.edu/alladik/files/selberg-note-on-a-paper-by-sathe-1953.pdf#page=3) gives the compact-parameter local coefficient law. Equivalently, use \(\zeta(s)^z G(s,z)\) for the Dirichlet series of \(z^{\omega(n)}\): the saddle at \(s_0=j/w>1\) gives
\[
f_j(Y)=(1+o(1))K(s_0)(1-s_0^{-1})^{-1} e^{-w}w^j/j!,\quad
K(z)=G(1,z)/\Gamma(z).
\]
This is uniform for \(s_0\) in a compact subset of \((1,\infty)\). The tail multiplier \(1/(1-z^{-1})\) is bounded on a circle of radius \(s_0\); the proof and the Haar generating product are recorded in [the gamma-defect calculation](https://github.com/eliottcassidy2000/math/commit/55bb12cabcb8aa94e23c18a054061fd49c452e53). When \(t=O(\sqrt L)\), comparing saddles gives, uniformly,
\[
f_j(Y)/\mu_X=(1+o(1))\,e^{-\gamma(r-1)}\Gamma(r)^{-1}
\exp\{t+j\log(1-t/L)\}.
\]

Partial summation for the weight \(1/[Y(\log Y)^\alpha]\) has bulk integral
\[
\int_{2}^{X} f_j(Y)(\log Y)^{-\alpha}(1+\alpha/\log Y)\,\frac{dY}{Y}.
\]
On changing to \(t\), the weight becomes \((\log X)^{1-\alpha} e^{-(1-\alpha)t}(1+\alpha e^{t-L})\,dt\). The combined exponent is \(\alpha t+j\log(1-t/L)\). At \(t=u\sqrt L\) this tends to \(\lambda u-ru^2/2\); the endpoint term at \(X\) is smaller than the claimed main term by \(O(1/(\sqrt L\log X))\). There is no term from \(n=1\) for large \(j\). For a cumulative law \(U\le b\), integrate only \(0\le t\le b\sqrt L\); the corresponding lower boundary term at \(Y=\exp(e^{L-b\sqrt L})\) is negligible by the same estimate.

For domination on \(0\le t\le\epsilon L\) with fixed sufficiently small \(\epsilon>0\), compact-saddle uniformity and \(\log(1-x)\le-x-x^2/2\) give an integrable bound \(C e^{\lambda u-cu^2}\). On \(t\ge\epsilon L\), use the nonnegative moment bound \(f_j(Y)\le C s^{-j}(\log Y)^{s-1}\) with \(s=R/(1-\epsilon)>R\), valid down to \(Y=2\) by compact-parameter Selberg–Delange and a constant enlargement on bounded \(Y\). At \(t=\epsilon L\) the normalized exponent is at most \((\epsilon+\log(1-\epsilon))RL+O(\sqrt L)\), strictly negative linear in \(L\). It subsequently decreases with slope \(-(s-\alpha)\), bounded away from zero. Stirling's formula costs only a polynomial factor in \(L\), so the entire remaining range is negligible. Dominated convergence proves both claims.

For the truncated prime bank, all hit indicators below \(X^\theta\) agree exactly with the full bank by the delayed active rule; any lost contributions lie in \(0\le t\le-\log\theta\). The full-bank estimate bounds that fixed-length part by \(O(1/\sqrt L)\) of the target total. This argument does not give the interpolation for \(-\log\theta\) comparable to \(\sqrt L\), where a fixed-fraction window no longer resolves the lost mass.

## Archive and checks

The [March prime-torus helix](https://github.com/eliottcassidy2000/math/commit/b23356da6ab60b50e3e2e0591187e224725483d1) distinguishes the first traversal and a full CRT orbit. The [June metagraph second moment](https://github.com/eliottcassidy2000/math/commit/849ebd1dc35d97118796a04959fdac7afea4281c) illustrates a canceled leading term exposing the next scale; here the corresponding cancellation is between the drift \(\alpha\) and the quota saddle \(R\), not an identity of the two objects. The [August harmonic boundary ledger](https://github.com/eliottcassidy2000/math/commit/c11a0225deb3fd6e9cff88b34087c6aae53bbe22) emphasizes why a period count and its early-window weight must not be substituted for one another. The supplied replay gives nine quadrature diagnostics on the limiting kernel and 31 exact checks of the truncated-bank prefix identity; the asymptotic itself is analytic.

~~~js
function trap(f,a,b,n){const h=(b-a)/n;let s=(f(a)+f(b))/2;for(let k=1;k<n;k++)s+=f(a+k*h);return h*s;}
let checks=0;
for(const r of [1.25,2,3])for(const d of [-2,0,2]){
 const f=x=>Math.exp(d*x-r*x*x/2), goal=trap(f,0,12,4800);
 function mass(L){const j=Math.round(r*L);return trap(u=>u>=Math.sqrt(L)?0:Math.exp(d*u+j*(Math.log1p(-u/Math.sqrt(L))+u/Math.sqrt(L))),0,12,4800)}
 const a=mass(400),b=mass(10000);
 if(Math.abs(b-goal)>Math.abs(a-goal)||Math.abs(b/goal-1)>.06)throw Error([r,d,a,b,goal]); checks++;
}
const M=2048,A=new Uint8Array(M+1),B=new Uint8Array(M+1);let checked=0;
for(let p=2;p<=M;p++)if(!A[p])for(let j=p;j<=M;j+=p){A[j]++;if(p<=32)B[j]++}
for(let j=2;j<=32;j++){if(A[j]!==B[j])throw Error("delayed trace");checked++}
console.log({checks,checked});
~~~
