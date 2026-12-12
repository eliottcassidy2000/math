# All-order asymptotics for the cycle-tile compatibility degree

2026-12-12 · **PROVED** via factorial-series calculus. This counts the neighborhood of a *fixed* ordered cycle tile, not a maximum family of mutually compatible orders.

Write \(c_n\) for the number of permutations on \(n\) gaps compatible with the same fixed order, counting that order itself. [Shannon's skew-interval theorem](https://github.com/eliottcassidy2000/math/commit/2f16be0bdaf4d5aea5f564fd9ccb97c58dfb4224) gives \(c_n/n!=e^{-1}(1-3/n)+O(n^{-2})\). Using the substitution formula as an exact input, we obtain the complete asymptotic expansion. In particular
\[
 \frac{c_n}{n!}=\frac1e\left(1-\frac3n-\frac3{n(n-1)}
       -\frac{13}{3n(n-1)(n-2)}
       -\frac{39}{n(n-1)(n-2)(n-3)}\right)+O(n^{-5}).
\]
Here the basis consists of reciprocal falling factorials: for example the \(n^{-3}\) coefficient in ordinary inverse powers is \(-22/(3e)\), not \(-13/(3e)\).

## Formal identity for all coefficients

Set \(P(x)=\sum_{n\ge1}n!x^n\), \(C(x)=\sum_{n\ge1}c_nx^n\), and \(Q(w)=w^2/(1+w)\). Shannon's exact substitution formula is \(C^{-1}=P^{-1}+Q\), with superscript \({}^{-1}\) denoting formal composition inverse. Equivalently set \(U=x-Q(C)\); then \(C=P(U)\). Thus \(U=x-x^2-x^3-x^4-5x^5-\cdots\). Define
\[
 D(x)=U'(x)\frac{x}{U(x)}
       \exp\left(1+\frac1x-\frac1{U(x)}\right).
\]
This is an ordinary formal series; the pole terms cancel and the exponent's constant is 0. For each fixed \(r\ge1\),
\[
 c_n=e^{-1}\sum_{j=0}^{r-1}[x^j]D(x)\,(n-j)!+O_r((n-r)!).
\]

To justify the full scale and the remainder, use [Borinsky's factorial asymptotic derivation and composition theorem](https://arxiv.org/abs/1603.01236), with \(\alpha=\beta=1\). In this normalization the operator \(\mathcal A\) returns the coefficients of \((n-j)!\), so \(\mathcal A P=1\); an analytic series has \(\mathcal A=0\). The relevant ring is closed under composition and inverse of series tangent to the identity. It contains \(P,Q,P^{-1},C,U\), by the displayed exact identities. The composition rule gives
\[
 \mathcal A U=-Q'(C)\mathcal A C,\qquad
 \mathcal A C=P'(U)\mathcal A U+
   \frac{x}{U}\exp\left(\frac1x-\frac1U\right).
\]
Ordinary differentiation of \(U=x-Q(P(U))\) gives \(1+Q'(C)P'(U)=1/U'\). Substitution yields \(\mathcal A C=e^{-1}D\). Expanding through degree 4 gives \(D=1-3x-3x^2-(13/3)x^3-39x^4+O(x^5)\). No convergence of the generating functions is assumed.

## Dictionary and three independent archive links

* The objects are relative gap orders, with a compatibility edge when no interval splits into two reversed adjacent blocks. Substitution into gap blocks makes the forbidden skew node local; discarding the full tree for its degree count loses which pairs can coexist, so this does not improve the clique-rate bound. The first obstruction not visible by checking only adjacent descending pairs is the three-gap order \(231\). In the tournament dictionary the analogous sidecar is a marked editing chart, not an identification of this symmetric graph with an arc-reversal metagraph.
* [A000568 rigid marked seam cubes](https://github.com/eliottcassidy2000/math/commit/b0fafe559373664e68fc2e8e1f3157bc6fad8ef9) suggested keeping exact construction coordinates rather than inferring simultaneous compatibility from one local degree. The distinction here is between a fixed-reference substitution tree and joint constraints on several references.
* [One-hole charts for odd-uniform loose cycles](https://github.com/eliottcassidy2000/math/commit/1b25aa0ca211f9dfed26de8f75a662f55152827f) suggested checking the actual overlap offset before combining charts. Here the argument shift \(U\), though it differs from \(x\) only quadratically, forces the nonunit leading factor \(e^{-1}\); deleting the shift prior to extraction would miss it.
* [Formal factorial-to-tame binomial handoffs](https://github.com/eliottcassidy2000/math/commit/0a5d42b994571d7f79c1ad43dcb651d81eaccecc) suggested making the coefficient basis explicit. Here comparing ordinary powers versus falling factorials catches the first discrepancy at order \(n^{-3}\). This is a methodological parallel, not a shared asymptotic theorem.

### Exact coefficient replay (JavaScript function body)

The reported coefficient fractions are for \(D\), so they must be multiplied by \(e^{-1}\) for the expansion of \(c_n\).

~~~js
const N=13;
function mul(a,b){return a.map((_,i)=>a.slice(0,i+1).reduce((s,x,j)=>s+x*b[i-j],0n))}
function compose(a,b){let p=[1n,...Array(N).fill(0n)],c=Array(N+1).fill(0n);for(const z of a){c=c.map((x,j)=>x+z*p[j]);p=mul(p,b)}return c}
function inv(a){let b=[0n,1n,...Array(N-1).fill(0n)];for(let j=2;j<=N;j++)b[j]=-compose(a,b)[j];return b}
let p=[0n,1n];for(let j=2;j<=N;j++)p[j]=BigInt(j)*p[j-1];
let q=inv(p);for(let j=2;j<=N;j++)q[j]+=j%2?-1n:1n;
let ans=inv(q);
const fact=p.map((v,i)=>i===0?1n:v); const u=compose(inv(p),ans);
const ar=[1n];for(let j=1;j<N;j++)ar[j]=-ar.reduce((s,x,i)=>s+x*u[j-i+1],0n);
const E=ar.slice(1).map(x=>-x); E[0]=0n;
const ep=[1n];for(let j=1;j<=8;j++){let a=0n;for(let k=1;k<=j;k++)a+=BigInt(k)*E[k]*fact[j-1]/fact[j-k]*ep[j-k];ep[j]=a}
const pref=ar.slice(0,9).map((_,j)=>ar.slice(0,j+1).reduce((s,x,i)=>s+x*BigInt(j-i+1)*u[j-i+1],0n));
let coef=pref.map((_,j)=>pref.slice(0,j+1).reduce((s,x,i)=>s+x*ep[j-i]*fact[j]/fact[j-i],0n));
return [u.slice(0,10).map(String),coef.map((x,i)=>x+'/'+fact[i])];
~~~
