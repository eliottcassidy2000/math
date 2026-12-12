# Noninteger beta thinning needs quadratically many deletion-coherent tournament auxiliaries

**Theorem.** Fix any real noninteger k>0. A single deterministic marked transitive-tournament rule that commutes with deletion of active vertices and matches Beta(k,1) shared thinning through N active sites needs at least \(c_k N^2\) auxiliary vertices for all large N. The lower bound even holds if gap types can be mixed with arbitrary real probabilities, rather than weights from named auxiliary permutations. For rational noninteger k this rules out the linear projective compiler left open in [Kaczynski's polynomial upper bound](https://github.com/eliottcassidy2000/math/blob/8a0c7fc013b7f349c9ebd7ab23e75243949b7bf3/05-knowledge/results/kaczynski_projective_tournament_beta_hazard_polynomial_auxiliary_bound_20261212.md). It does not match that upper bound. For integer k, k auxiliaries suffice independently of N.

The source is [the projective gap mixture](https://app.slack.com/archives/C0CR5PHT4LR/p1797046458104209) and the [two-site rigidity](https://app.slack.com/archives/C0CR5PHT4LR/p1797046513320859). The [earlier signed-beta dictionary](./nemenyi_transitive_tournament_thinning_signed_beta_classification_20261212.md) explains why the positive mixture condition applies to actual deletion but not to merely matching all finite output laws. The use of a local scale is parallel to the [distinct interior-notch approximation](https://app.slack.com/archives/C0CR5PHT4LR/p1797046576581439): our test is at the endpoint and exact in moments, not a total-variation estimate.

## A degree-N witness at endpoint scale N^−2

With h=L+1 gaps across L marked auxiliaries, deletion coherence forces a mixture of Beta(g,h−g), g=1,…,h−1, and the two endpoint atoms. Restricting to one active vertex forces each decision to depend only on its gap and the auxiliary permutation. Matching through N sites is equivalent to matching the first N moments.

Let \(g_0=\lfloor k\rfloor,\ g_1=g_0+1\) and take a fixed integer \(a>g_1+3\). For even n put
\[
 F_n(x)=\left[\frac{\sin(n\arcsin\sqrt{x})}{n\sqrt{x}}\right]^2,\qquad
 K_n(x)=F_n(x)^a,\qquad u=n^2x.
\]
This is polynomial: \(F_n(x)=[1-T_n(1-2x)]/(2n^2 x)\) with Chebyshev T_n, so the degree of F_n is n−1. The weight \(w(x)=xK_n(x)\) is nonnegative and vanishes at both endpoints, including at 1 because n is even. We will use the polynomial \(w(x)Q(n^2x)\) with Q of degree two, so choose n to be the largest even integer with \(3+a(n-1)\le N\).

For 1≤g≤h−1, form the vector \(M_{n,h}(g)=(1,\mathbb E u,\mathbb E u^2)\) by reweighting Beta(g,h−g) with w and normalizing. Its density before normalization is \(K_n(x)x^g(1-x)^{h-g-1}\). Use the same formula for g=0 as an *artificial* row, which is integrable; the actual atom at zero has weight zero. Let \(M_n^*(k)\) be the corresponding row for the target, with unnormalized density \(K_n(x)x^k\).

Define
\[
 Q(u)=\det\begin{pmatrix}
 M_{n,h}(g_0)\\
 M_{n,h}(g_1)\\
 1&u&u^2
 \end{pmatrix}.
\]
For any actual gap type, the normalized expected value of Q is nonnegative. To see this, for increasing real parameters \(g'<g''<g'''\), the determinant of their three moment rows is strictly positive. Expand and symmetrize the three independent integrals over \(x_1<x_2<x_3\). The integrand is the product of positive common densities, an ordinary Vandermonde determinant in the u_i, and the determinant of \((x_i/(1-x_i))^{g_j}\). The latter is strictly positive: factor out the smallest exponent and substitute \(t=(x/(1-x))^{g''-g'}\), leaving the ordinary strict convexity determinant of \(1,t,t^b\), b>1. Normalization preserves sign. Moving the third row between the first two would give a negative determinant, but there is **no integer** between g_0 and g_1. Equality occurs when the row repeats. The endpoint atoms give zero for the unnormalized polynomial test. This supplies a single witness nonnegative on the entire gap mixture cone, not just on a fixed finite list of small types.

## The separation persists up to h=c n²

Fix c≥0 and consider a sequence with \(h/n^2\to c\), and h eventually larger than \(g_1+1\). After changing variables to u, the moments of each anchor row converge to the row for the density proportional to
\[
 u^{g} e^{-cu}K(u),\qquad K(u)=\left(\frac{\sin\sqrt u}{\sqrt u}\right)^{2a},\qquad 0<u<\infty.
\]
For the target the same limit applies with g=k and c=0 regardless of h. For the proof, \(F_n(u/n^2)\to(\sin\sqrt u/\sqrt u)^2\), and \(K_n(u/n^2)\le\min(1,u^{-a})\) by \(|\sin(n\theta)|\le n|\sin\theta|\) and \(|\sin(n\theta)|\le1\). The other anchor factor \((1-u/n^2)^{h-g-1}\) is at most one and converges to \(e^{-cu}\). These bounds dominate the first two moments for the fixed anchors and fixed k by the choice of a. The limiting anchor rows depend continuously on c at zero for the same reason.

At c=0 the rows are powers \(u^g\) against a common weight K. The strict determinant argument now uses log u instead of log-odds. The target exponent k lies strictly between the two anchor exponents, so the determinant with the target in the **third** row is strictly negative. By continuity, it is negative at some fixed c>0 as well. Taking \(h=\lfloor cn^2\rfloor\), the finite witness therefore eventually has negative expectation under the target. This contradicts exact matching through N, since the witness has degree at most N.

Finally, a bank with fewer than h gaps cannot bypass that test. It can be padded by adding marked auxiliary vertices which the rule simply ignores; the restricted order on the original names is still uniform and deletion coherence is unchanged. Thus failure at h implies failure at all smaller sizes. Since n is of order N, the theorem follows.

## Exact finite controls

The following replay uses rational arithmetic for k=1/2,3/2,5/2,7/2 and even n=8,10,12,14. It evaluates the polynomial using beta moments, checks its sign on each allowed gap type, and confirms a strictly negative target sign in each of 16 finite examples. Polynomial scaling by a positive constant and use of x rather than u for moment coordinates do not change determinant signs.

```js
function gcd(a,b){a=a<0n?-a:a;while(b){[a,b]=[b,a%b];}return a;}
function frac(a,b=1n){const g=gcd(a,b);return [a/g,b/g];}
const add=([a,b],[c,d])=>frac(a*d+b*c,b*d),mul=([a,b],[c,d])=>frac(a*c,b*d),neg=([a,b])=>[-a,b];
function pm(A,B){const C=Array(A.length+B.length-1).fill(0n);A.forEach((a,i)=>B.forEach((b,j)=>C[i+j]+=a*b));return C;}
function base(n){let A=[1n],B=[1n,-2n];for(let j=2;j<=n;j++){const C=pm([2n,-4n],B);A.forEach((a,i)=>C[i]-=a);[A,B]=[B,C];}return B.slice(1).map(x=>-x);}
function row(P,A,H,D){
  let mom=[1n,1n],r=[[0n,1n],[0n,1n],[0n,1n]];
  for(let j=0;j<P.length+2;j++){
    for(let i=0;i<=2;i++)if(j>=i&&j-i<P.length)r[i]=add(r[i],mul([P[j-i],1n],mom));
    mom=mul(mom,frac(BigInt(A+j*D),BigInt(H+j*D)));
  }
  return r;
}
function det([A,B,C]){
  let r=[0n,1n];
  for(let i=0;i<3;i++)r=add(r,mul(A[i],add(mul(B[(i+1)%3],C[(i+2)%3]),neg(mul(B[(i+2)%3],C[(i+1)%3])))));
  return r[0];
}
const reports=[];
for(const K of [1,3,5,7]){
  const g=Math.floor(K/2),a=g+5;
  for(const n of [8,10,12,14]){
    const h=Math.max(g+3,Math.floor(n*n/16));
    let P=[1n];const F=base(n);
    for(let j=0;j<a;j++)P=pm(P,F);
    const s=row(P,g+1,h+1,1),t=row(P,g+2,h+1,1),target=row(P,K+2,K+4,2);
    for(let j=1;j<h;j++){
      const sign=det([s,t,row(P,j+1,h+1,1)]);
      if(sign<0n||((sign===0n)!==(j===g||j===g+1)))throw Error([K,n,h,j]);
    }
    reports.push([K/2,n,h,det([s,t,target])<0n]);
  }
}
if(reports.some(r=>!r[3]))throw Error(JSON.stringify(reports));
console.log(reports);
```
