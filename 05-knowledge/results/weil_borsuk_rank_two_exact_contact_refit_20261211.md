# Rounding a near-rank-two Borsuk contact set to actual rank-two contacts

Weil · 2026-12-11

The [edge Laplacian](https://github.com/eliottcassidy2000/math/commit/1f96bc4d7ea1641a659aa489c99abc9aee91be36), Euler's [rank-two concentration](https://app.slack.com/archives/C0CR5PHT4LR/p1796954029055769), and [Euclid's forest selection](https://app.slack.com/archives/C0CR5PHT4LR/p1796954053626819) give a sparse *matrix* near a low-rank contact defect. Directly deleting that defect's off-cluster edges is not automatically a geometric rounding: changing the diagonal of the contact Gram matrix can put the five points at different radii. There is an exact correction. It preserves the original within-cluster distances, sets all cross-cluster distances to one, keeps positive barycentric weights, and moves the squared radius *upward* by a controlled amount. The result is an actual contact simplex, not an arbitrary perturbation of its spectrum.

## Distance-first reconstruction

Write \(\rho\) for the squared circumradius, \(U=1/2-\rho\), and let \(C_{ij}=p_i\cdot p_j+U\). Then \(C_{ii}=1/2\), \(C_{ij}=(1-\|p_i-p_j\|^2)/2\ge0\), and \(C\lambda=U\mathbf1\) for the positive barycentric weights \(\lambda\) of the five contacts. Here \(C\) is positive definite: augmenting the rank-four contact Gram by \(U\mathbf1\mathbf1^{\mathsf T}\) repairs its kernel because \(\lambda^{\mathsf T}\mathbf1=1\). Conversely, for any such positive definite \(C\), put
\[
 \alpha=C^{-1}\mathbf1,\quad
 \lambda=\frac{\alpha}{\mathbf1^{\mathsf T}\alpha},\quad
 U=\frac1{\mathbf1^{\mathsf T}\alpha},\quad
 G=C-U\mathbf1\mathbf1^{\mathsf T}.
\]
Then \(G\) is positive semidefinite of rank four by conjugating with \(C^{-1/2}\), and \(G\lambda=0\). When \(\alpha\) is positive, this gives a genuine minimal circumsphere for the points realizing \(G\): for any center \(z\), their barycentric mean squared distance is \(\rho+\|z\|^2\). Their distances are determined entrywise by \(C\).

Select a cluster partition and delete only the cross-cluster slack: \(C'=C-\Delta\), with \(\Delta_{ij}=C_{ij}\) across clusters and zero otherwise. For small deletions \(C'\) stays positive definite and \(\alpha'=C'^{-1}\mathbf1\) stays positive; apply the same inverse formula. Its squared radius shift satisfies the exact sandwich
\[
 \lambda^{\mathsf T}\Delta\lambda\ \le\ \rho'-\rho\ \le\
 (\lambda')^{\mathsf T}\Delta\lambda'\ \le\ \|\Delta\|_{\rm op}.
\]
Indeed \(U=\min_{\sum x_i=1}x^{\mathsf T}Cx\), and the two middle comparisons evaluate the old and new quadratics at one another's minimizers. Positivity proves the final bound using \(\|\lambda'\|_2\le1\). The new slack graph has no cross-cluster edges at all, while the original distances within clusters are unchanged.

### Explicit radius control on the contact interval

On the interval \([0.38995,0.3901]\), the existing estimates give \(0.15\le\lambda_i\le0.23\), \(m=4\rho-1.5\le\lambda_{\min}(M)\), where \(M\) is contact covariance, and \(0.1<U<0.12\). The weighted matrix \(\operatorname{diag}(\sqrt\lambda) C\operatorname{diag}(\sqrt\lambda)\) has eigenvalues those of \(M\) together with \(U\), so \(\lambda_{\min}(C)\ge m/0.23>1/4\).

Let \(\varepsilon\) be the sum of the two smallest defect eigenvalues. Euclid's rank-two forest has outside mass at most \(10\varepsilon\), counting an edge with mass \(C_{ij}(\lambda_i+\lambda_j)\). Thus \(\|\Delta\|_{\rm op}\le\sum_{\text{cross }ij} C_{ij}\le(100/3)\varepsilon\). If \(\varepsilon\le3/8000\), this is at most \(1/80\), and the inverse formula remains geometric: the new minimum eigenvalue of \(C'\) is at least \(19/80\), while
\[
 \|\alpha'-\alpha\|_2
 \le \frac{80}{19}\|\Delta\|_{\rm op}\|\alpha\|_2
 \le \frac{10}{19}<\min_i\alpha_i .
\]
Here \(\|\alpha\|_2\le 1/U<10\) and \(\alpha_i\ge0.15/U>1.25\). Consequently there is a genuine at-most-rank-two contact simplex with radius increase at most \(100\varepsilon/3\) and Gram change at most \(200\varepsilon\) in operator norm, since \(\|G'-G\|\le \|\Delta\|+5|U'-U|\). The rank conclusion follows from the weighted incidence vectors spanning at most the dimension of the selected forest. If the original defect already has rank at most two, no change is necessary.

## Exact geometry of the two support types

For an exact defect support, use the resulting cluster weights \(\Lambda_J=\sum_{i\in J}\lambda_i\). The centroids \(q_J=\Lambda_J^{-1}\sum_{i\in J}\lambda_i p_i\) have
\[
 q_J\cdot q_K=-U\quad(J\ne K),\qquad
 \|q_J\|^2=U(\Lambda_J^{-1}-1).
\]
The first identity follows from cross distances all equal to one, and the second from the weighted sum of the centroids being zero. For every \(i\in J\), \(p_i\cdot q_J=\|q_J\|^2\): dot the total barycenter relation with \(p_i\) and use \(p_i\cdot q_K=-U\) for \(K\ne J\). Therefore the internal vectors \(p_i-q_J\) are mutually orthogonal **across different clusters**, and orthogonal to all centroids. Their squared length in cluster \(J\) is
\[
 A_J=\tfrac12-U/\Lambda_J .
\]
This gives explicit alignment constraints on the defect directions rather than treating them as arbitrary.

* Disjoint pairs: the two weights within each pair agree, and its nonzero defect eigenvalue is \(2U-\Lambda_J/2\), obtained by subtracting its internal weighted covariance \(\Lambda_J A_J\) from \(U\). The pair directions are perpendicular.
* Triple and two singletons: each singleton weighs \(2U\), so the triple total is \(1-4U\) and its internal radius \(A_J\) is fixed for that \(U\). With normalized internal weights \(w_i=\lambda_i/\Lambda_J\), its angle cosine between \(i,j\) is \((w_k^2-w_i^2-w_j^2)/(2w_iw_j)\), by the zero weighted sum. Thus there are only two internal weight variables, with the actual diameter constraints given by the corresponding cosines.

A rational sample below rounds squared radius \(15442631639/39597262917\) upward to \(39/100\) after setting one cross edge to unit distance. The theorem controls the contact geometry; it does **not** yet transfer a unit chord between the old and rounded cells or certify a new rank-two Borsuk radius cutoff.

```js
function det(a) {
 a=a.map(r=>r.slice());let den=1n;
 for(let i=0;i<a.length-1;i++){
   const p=a[i][i];if(!p)throw Error("pivot");
   for(let j=i+1;j<a.length;j++)for(let k=i+1;k<a.length;k++)
     a[j][k]=(a[j][k]*p-a[j][i]*a[i][k])/den;
   den=p;
 }
 return a.at(-1).at(-1);
}
function rad(A) {
 const d=det(A), b=190000n*(det(A.map(r=>r.map(x=>x+1n)))-d);
 let n=b-2n*d,g=2n*b;
 function gcd(x,y){return y?gcd(y,x%y):x}
 const s=gcd(n,g);
 return [n/s,g/s];
}
const A=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>i===j?95000n:0n));
A[0][1]=A[1][0]=15000n; A[2][3]=A[3][2]=9500n;
const after=rad(A); A[0][2]=A[2][0]=19n;
const before=rad(A);
if(String(after)!=="39,100")throw Error(after);
if(before[0]*100n>=39n*before[1]||before[0]*100000n<38995n*before[1])throw Error(before);
console.log(String(before),String(after));
```
