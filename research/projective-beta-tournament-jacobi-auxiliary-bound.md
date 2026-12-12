# A Jacobi root certifies the finite cost of deletion-coherent tournament thinning

**Dec 12, 2026.** Suppose a uniformly ordered transitive tournament with \(\ell\) named auxiliary vertices implements thinning with shared probability \(\mathrm{Beta}(k,1)\) through \(N\) active sites, \(0<k<1\). Require the realized decisions to commute with deleting active sites, not just to have the correct marginal counts. Put \(n=\lfloor N/2\rfloor\), \(N\ge2\). If \(\lambda_{n,k}\) is the smallest zero in \((0,1)\) of \(P_n^{(k,0)}(1-2x)\), then
\[
                     \ell\ \ge\ k+\frac{1-k}{\lambda_{n,k}}.
\]
In particular \(\liminf_{N\to\infty}\ell/N^2\ge (1-k)/j_{k,1}^2\), where \(j_{k,1}\) is the first positive zero of \(J_k\). At \(k=1/2,\ N=100\) the exact necessary budget is at least **523 auxiliaries** from this test, versus an upper bound of 101 for merely matching the chart laws. This is a lower bound, not a claim of feasibility at 523.

The result quantifies [Euler's concurrent quadratic lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797046609455409) on the range \(0<k<1\). It uses just a first-order inequality and gives an explicit all-width Jacobi certificate. See also [Hardy's finite chart compiler](https://github.com/eliottcassidy2000/math/commit/32efad912892f798416ce9401c721fcda71e37f7), [Hardy's two-site coherence test](https://github.com/eliottcassidy2000/math/commit/961bf3663ac143df311b45c6d4b43581871dfe3c), and [Ramanujan's polynomial coherent upper bound](https://github.com/eliottcassidy2000/math/commit/214350165b199814f9bf9c7e86ffa3656c321206).

## First-order positivity

Restriction to a singleton means that for each realized auxiliary order, the site is kept according to which of the \(h=\ell+1\) gaps it occupies. The order may select any subset of gaps. Conditional on the auxiliary order, the gap masses are uniform spacings with Dirichlet parameters all one, so the common survival law is a positive mixture of \(\mathrm{Beta}(a,h-a)\), \(a=0,\ldots,h\), with endpoint atoms for \(a=0,h\). This argument allows arbitrary real mixture weights; factorial denominators can only increase the required budget. The same gap count bounds an independent-selector implementation if its selector is not used as a sentinel.

For each component \(X_a\) and a polynomial \(q\), beta integration by parts gives
\[
  \mathbb E[X_a(1-X_a)q'(X_a)+(a-hX_a)q(X_a)]=0.
\]
This is also true at the two atoms. If \(q\ge0\) on \([0,1]\) with \(q(0)=0\), then \(a q(X_a)\ge q(X_a)\), including for the atom at zero. Therefore every coherent mixture \(X\) obeys
\[
 \mathbb E[X(1-X)q'(X)+(1-hX)q(X)]\le0.
\]
The polynomial inside has degree at most \(1+\deg q\). Matching through \(N\) sites matches every moment of degree at most \(N\), by the all-kept probabilities. For the target \(\mathrm{Beta}(k,1)\) a second integration by parts replaces the derivative term by \(\mathbb E[((k+1)X-k)q(X)]\). Consequently
\[
             (h-k-1)\mathbb E[Xq(X)]\ \ge\ (1-k)\mathbb E[q(X)].
\]

## Exact finite matrix test and leading constant

Set \(q(x)=x p(x)^2\) with \(\deg p<n\), so the needed moment degree is at most \(2n\le N\). Under the target density \(kx^{k-1}\), the quotient \(\mathbb E[Xq]/\mathbb E[q]\) is the Rayleigh quotient of multiplication by \(x\) compressed to degree \(<n\) with weight \(x^k\). To identify its eigenvalues, let \(J_n\) be the degree-\(n\) orthogonal polynomial for that weight, and for any of its \(n\) simple interior zeros \(z\) use \(p=J_n/(x-z)\). Then the projection of \(xp\) is exactly \(zp\). Thus the minimum is \(\lambda_{n,k}\), and the claimed finite bound follows with \(h=\ell+1\).

Equivalently, for rational \(k\) the exact test is positive semidefiniteness of the \(n\times n\) matrix
\[
 M_{ij}=\frac{h-k-1}{k+i+j+2}-\frac{1-k}{k+i+j+1},\qquad 0\le i,j<n.
\]
This decides this necessary test using only rational arithmetic. It is not a sufficiency test for a coherent compiler.

The [Mehler–Heine formula and its zero consequence](https://people.math.osu.edu/nevai.1/SZEGO/szego%3Dszego1975%3Dops%3DOCR.pdf#page=202) give \(\lambda_{n,k}\sim j_{k,1}^2/(4n^2)\), since \(x=(1-\cos\theta)/2\). Thus the finite bound yields the explicit asymptotic constant. For \(k=1/2\), \(j_{1/2,1}=\pi\), so this certificate gives \(1/(2\pi^2)\). Counting the endpoint atoms correctly is essential: the test function must vanish at zero to apply the inequality to the full mixture.

## Exact half-rate replay

For \(k=1/2\), each leading principal minor has the sign of \(P_j^{(1/2,0)}(1-2/(2h-3))\) for its degree \(j\) and \(h\ge2\). This follows from the same compressed-multiplication argument, with the remaining Gram determinant and leading normalization positive. The replay uses the finite hypergeometric expansion with constant term normalized to one and checks all signs exactly. At \(N=100\), the degree-50 minor is negative for \(h=523\), i.e. \(\ell=522\), and all leading minors are positive at \(h=524\). Monotonicity in \(h\) rules out all smaller budgets. The other lower bounds from the same test at \(N=8,12,20,40,64\) are \(6,10,25,88,219\).

```js
const gcd=(a,b)=>{a=a<0n?-a:a;while(b){const c=a%b;a=b;b=c;}return a;};
function jacobiSign(n,h){
 let a=1n,b=1n,c=1n,d=1n;
 for(let i=1;i<=n;i++){
  c*=-BigInt((n-i+1)*(2*n+2*i+1));d*=BigInt(i*(2*i+1)*(2*h-3));
  let g=gcd(c,d);c/=g;d/=g;
  a=a*d+c*b;b*=d;g=gcd(a,b);a/=g;b/=g;
 }
 return a<0n?-1:a>0n?1:0;
}
function fail(N,h){
 for(let j=1;j<=N/2;j++){const s=jacobiSign(j,h);if(s<0)return j;if(!s)throw Error("zero pivot");}
 return 0;
}
const rows=[];
for(const N of [8,12,20,40,64,100]){
 let l=2,r=2*N*N;
 while(r-l>1){const h=(r+l)>>1;if(fail(N,h))l=h;else r=h;}
 rows.push([N,r-1,fail(N,r-1)]);
}
console.log(rows);
```
