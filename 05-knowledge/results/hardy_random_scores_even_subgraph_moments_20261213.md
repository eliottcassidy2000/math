# Exact finite-score dependence in a random tournament

[Hadamard's Gaussian argument](https://github.com/eliottcassidy2000/math/blob/aea5e51c241f0eb72083de8e93541c619f6fcbd9/research/random_tournament_balancing_distance_gaussian_fluctuations_20261213.md) observes that even degree statistics are pairwise independent. The following expansion accounts for their higher dependence exactly: it is indexed by *even subgraphs*. Triangles give the first nonzero mixed centered moment; quadrilaterals give the next one. As an application, the triangle deficit has exact variance and exact third cumulant in every order.

## Even-subgraph rule

Let \(\epsilon_{ij}\) be the fair sign of arc \(i\to j\) in an independent uniform labeled tournament, setting \(\epsilon_{ji}=-\epsilon_{ij}\). Put \(S_i=\sum_{j\ne i}\epsilon_{ij}=2d_i-(n-1)\). For selected distinct vertices \(V\), let \(Z_i=f_i(S_i)-\mathbb E f_i(S_i)\), each \(f_i\) an even function. In the Fourier expansion in the \(n-1\) *outgoing* signs at \(i\), let \(c_{i,k}\) be the common coefficient of monomials of degree \(k\); this is common by permutation symmetry. Centering removes degree zero; evenness removes every odd degree.

Multiply the expansions. An edge variable appearing in only one factor has mean zero; surviving edges must appear once at both endpoints, hence stay within \(V\). Each contributes \(\epsilon_{ij}\epsilon_{ji}=-1\). Thus exactly
\[
\mathbb E\prod_{i\in V}Z_i=
  \sum_{\substack{H\subseteq K_V\\
                  \deg_H(i)>0\text{ even for each }i}}
       (-1)^{|E(H)|}\prod_{i\in V}c_{i,\deg_H(i)}.
\]
The formula makes no independence assumption across all scores.

- With two distinct vertices the sum is empty. Indeed the centered mixed product vanishes for every pair of even functions, which gives actual pairwise independence of absolute scores.
- With three vertices the only term is the triangle: the moment is \(-\prod_i c_{i,2}\). With four there are three spanning four-cycles, giving \(3\prod_i c_{i,2}\).
- For \(f(x)=|x|\), the coefficient is \(c_2=\Pr(R=0)\) when \(n\) is odd, or \(\Pr(R=1)\) when \(n\) is even, where \(R\) is a sum of \(n-3\) fair signs. Indeed \(c_2=(\mathbb E|R+2|-\mathbb E|R|)/2\), and the symmetrized integrand is supported on \(|R|<2\). In particular the triangle term is nonzero at finite size in both parities.

## Exact triangle-deficit skewness

Let \(B=n(n^2-1)/24-C_3\), where \(C_3\) is the number of directed triangles. The [score identity](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md) gives \(B=\tfrac18\sum_i S_i^2\). For \(f(x)=x^2\), every degree-two coefficient is 2; no higher degree appears. Put \(m=n-1\). A single vertex has \(\operatorname{Var}(S_i^2)=2m(m-1)\) and third central moment \(8m(m-1)(m-2)\), by expanding moments of a sum of \(m\) independent fair signs. The two-equal mixed terms vanish by pairwise independence; each ordered distinct triple contributes \(-8\). Thus
\[
 \operatorname{Var} B=\frac{n(n-1)(n-2)}{32},\qquad
 \kappa_3(B)=\frac{n(n-1)(n-2)(n-4)}{64}.
\]
The exact standardized skewness for \(n\ge3\) is \(2\sqrt2(n-4)/\sqrt{n(n-1)(n-2)}\). In particular the triangle deficit is negatively skewed at order 3, has zero skew at order 4, and is positively skewed thereafter. This is a finite-moment result, not an Edgeworth expansion or an exact Gaussian law.

## Exact replay

Enumerate all orientations at orders 3 through 6 and check the pair, triangle, and quadrilateral centered products for absolute scores, with integers throughout.

```js
for(let n=3;n<=6;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const T=1<<E.length, N=BigInt(T), rows=[];
 let u=0n,h=0n;
 for(let m=0;m<T;m++){
   const v=Array(n).fill(0);
   E.forEach(([i,j],k)=>{const x=m>>k&1?1:-1;v[i]+=x;v[j]-=x;});
   const y=v.slice(0,4).map(x=>BigInt(Math.abs(x)));
   u+=y[0];h+=((m&1)===(m>>1&1)?1n:-1n)*y[0];
   rows.push(y);
 }
 for(let k=2;k<=Math.min(n,4);k++){
   const z=rows.reduce((a,y)=>a+y.slice(0,k).reduce((b,x)=>b*(N*x-u),1n),0n);
   const expected=k===2?0n:k===3?-(h**3n):3n*h**4n;
   if(z!==N*expected)throw Error("joint moment");
 }
}
```
