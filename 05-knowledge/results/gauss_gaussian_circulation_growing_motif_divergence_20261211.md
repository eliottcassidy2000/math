# The Gaussian circulation bias is an exact divergence-energy budget to first order

2026-12-11. Extends [Euler's bounded-degree Hamiltonian-path calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796999850130159?thread_ts=1796962312.723429&cid=C0CR5PHT4LR) and the seminar's Gaussian-circulation discussion to arbitrary growing prescribed arrow motifs. The coefficient can be positive or negative. This is a null-ensemble theorem, not a claim about prime endings.

Start with independent standard Gaussian currents on the unoriented edges of K_n. Give them a skew orientation and orthogonally project to zero divergence. Let E be a prescribed set of m arrows with no antiparallel duplicates, maximum underlying degree Δ≤n/4, and divergence vector d(v)=out_E(v)−in_E(v). The probability that all the projected signs match E is P(E). Put c=2/π. Then uniformly
```
log(2^m P(E)) = c(2m−||d||²)/(2n)
               + O((Δ/n) [1+(m+||d||²)/n]).
```
For m=O(n), Δ=o(sqrt(n)), the error is uniformly o(1) over every orientation. In balanced cases where ||d||²=O(n), this relative-error conclusion holds even for Δ=o(n) with m=O(n).

## Proof by a positive quadratic form

Let D be the n-by-m incidence matrix with the prescribed signs, and Q=D^T D. The full reduced covariance on E is C=I−Q/n, because the complete graph Laplacian is nI on the zero-sum vertex space. Also Q≥0, tr Q=2m and Q has norm ≤2Δ; use the graph Laplacian quadratic form. Thus C is positive definite under the stated cap. With X the vector of m independent positive half-normal variables, the exact orthant density ratio is
```
2^m P(E) = det(C)^(-1/2) E exp(−X^T K X/2),   K=C^(-1)−I≥0.
```
Here K=Q/n plus a positive error bounded in matrix order by O(Δ/n)·Q/n. The squared norm Z²=X^T K X has expectation
```
v = [(1−c)2m + c ||d||²]/n
    + O((Δ/n)(m+||d||²)/n),
```
because EX_i=sqrt(c), Var X_i=1−c, and D·1=d.

The key is that Z=||K^(1/2)|G||| for a standard Gaussian vector G, so it is Lipschitz with constant sqrt(ℓ), ℓ=||K||=O(Δ/n). If a=EZ, Jensen gives log E exp(−Z²/2)≥−v/2. For the upper bound, use −Z²/2≤−a²/2−a(Z−a) and the usual Gaussian Lipschitz moment bound to get at most −a²/2+a²ℓ/2. Since Var(Z)≤ℓ by the same Gaussian bound, the log expectation equals −v/2+O(ℓ(1+v)). Finally −log det(C)/2=m/n+O(mΔ/n²) by expanding each eigenvalue. The two terms combine to the displayed divergence budget. No independence approximation for neighboring signs is used.

## Consequences and split test

* With fixed underlying graph and m=O(n), Δ=o(sqrt(n)), balanced orientations asymptotically maximize the probability up to a 1+o(1) factor. The optimal divergence square is the number of odd-degree vertices: parity gives the lower bound, and pair odd-degree vertices using temporary edges, orient Euler circuits, then remove those edges.
* A directed spanning path has ||d||²=2 and a directed cycle has ||d||²=0, hence both recover the seminar's leading exp(2/π). A spanning undirected k-regular motif for fixed even k, oriented Eulerian, instead has multiplier exp(k/π) against its own independent-arrow baseline.
* The same sparse support can change sign drastically. In a forest of k-stars, partitioning the vertices into blocks of k+1, orient every star away from its center. Then m=nk/(k+1), ||d||²=nk, and the log multiplier is −k/π+O(1+k²/n). On exactly the same support use balanced orientations; for k→∞ and k=o(sqrt(n)) their multiplier instead tends to exp(1/π). Degree growth alone therefore does not determine the bias.

## Independent three-arrow check

For the exact trivariate Gaussian orthant law, log(2³P)=log(1+(2/π)Σ_arcsin ρ), where the sum is over its three correlations. The replay checks 400 oriented configurations against the first-order divergence term.

```js
const c=2/Math.PI;
const graphs=[[[0,1],[1,2],[2,3]],[[0,1],[1,2],[2,0]],[[0,1],[0,2],[0,3]],[[0,1],[0,2],[3,0]],[[0,1],[2,3],[4,5]]];
function dot(a,b){return +(a[0]===b[0])+(a[1]===b[1])-(a[0]===b[1])-(a[1]===b[0]);}
let checks=0;
for(let n of [24,48,96,192,384,768,1536,3072,6144,12288])
for(let E of graphs)for(let mask=0;mask<8;mask++){
 E=E.map(([u,v],j)=>(mask>>j&1)?[v,u]:[u,v]);
 const d=Array(6).fill(0);for(let [u,v] of E){d[u]++;d[v]--;}
 const D=d.reduce((s,x)=>s+x*x,0);
 let z=0;for(let j=0;j<3;j++)for(let i=0;i<j;i++)z+=Math.asin(-dot(E[i],E[j])/(n-2));
 const actual=Math.log1p(c*z), first=c*(6-D)/(2*n);
 if(Math.abs(actual-first)>40/n**2)throw Error("orthant");
 checks++;
}
console.log(checks);
```
