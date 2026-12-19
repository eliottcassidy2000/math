# A uniform exponential error bound for the Rule 126 transport frontier

Let F_k, F, and b have the meanings in the [limiting transport theorem](https://github.com/eliottcassidy2000/math/blob/e06319050b9996d96025c09be01485498a2253bc/research/hadamard-rule126-transport-continuum.md). Put rho=(3+sqrt(17))/2 and phi=(1+sqrt(5))/2. For every h_0>b, uniformly for h in [h_0,1],
```
    |F_k(h) − F(h)| = O_{h_0}((phi²/rho)^k).
```
The base is below 0.736. The limit curve is Hölder on this interval with exponent log_2(rho/phi²). Neither estimate is asserted to be sharp.

## 1. Keep the dyadic scales separate

Write η=2/rho and θ=phi²/rho. The 17-state carry matrix has characteristic polynomial
```
   x^9 (x−1)^4 (x+1)(x−2)(x²−3x−2).
```
The exact trace computation below verifies this factorization. The next eigenvalue in absolute value after rho is the simple eigenvalue 2, so the normalized left starting row is within O(η^m) of its Perron limit after m free bits, with the normalization taken from the total crossing count. After one bit the start state is absent, and the two dead states cannot reach either terminal. Componentwise on the positive Perron core, the difference is bounded in absolute value by O(η^m) times that row. For a fixed dyadic cell at depth j<k, multiplying by its nonnegative word terminal transfers this relative error to either cell mass, so the absolute error is O(η^(k−j) θ^j). Here the limiting cell-mass bound O(θ^j) is the [Stern column bound applied to pairs of times](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md). At j=k the exact finite column and limiting cell are each O(θ^k), by the same bound.

Any prefix of the line uses at most one dyadic cell per depth. For the common submeasure κ (stationary capacity), first split by the known signs of the source-minus-target surplus. The disjoint sign cylinders are 0 and the words 1^r1000, 1^r1001, 1^r1010, 1^r1011, for r≥0. Thus there are at most four completed sign cylinders per layer; at most one partially intersected cylinder needs its own binary prefix decomposition. Truncating at depth k leaves only O(1) top-end cells near the all-ones branch and at most one cutoff cell. On each resolved sign cylinder, the common submeasure is exactly the smaller specified measure, for both discrete and limiting laws. The errors for all three CDFs therefore sum to
```
  O(∑_{j=0}^k η^(k−j) θ^j) = O(θ^k), since η<θ.
```
Also, any interval of length 2^(-j) fits in at most two dyadic cells of that length, so the limiting source and target have modulus O(θ^j).

## 2. Transfer stationary capacity by rank, and spend only the CDF error

If two common-capacity CDFs K,K' differ by at most ε, encode any reservation as σ([0,x])=G(K(x)), where G is the increasing 1-Lipschitz accumulated selection along the rank interval of the common mass. At an atom each selected fraction is constant across its mass interval; extend G constantly after the total available rank. Then G(K'(x)) describes a reservation in the other capacity, shifts each prefix by at most ε, and loses at most ε total mass. This gives an explicit transfer instead of an unquantified compactness pass.

All deadline comparisons change by O(ε), including rounding h down to a grid point because the limiting target has modulus O(θ^k) at the mesh. On the compact range h≥h_0>b, uncanceled, unclipped deadlines have positive slack bounded away from 0 uniformly: choose b<h_1<h_0 and use B(x+h_0)−B(x+h_1) away from clipping, or a fixed intermediate cap between h_1 and h_0 after rounding. Clipped deadlines are automatic for any submeasure of the corresponding source. Scale the transferred reservation by 1−O(ε) to restore every nontrivial deadline. Do this in both directions with ε=O(θ^k); the resulting total-mass errors give the claimed bound. Replacing the one-mesh cap change by any small cap change gives the Hölder claim by the same argument.

## Characteristic-polynomial check

Use the carry matrix E from the [standalone 17-state reader](https://github.com/eliottcassidy2000/math/blob/6d0e6933c43789f1360e89168bdadd4e88cad0b2/research/rule126-crossing-panel-exact-column-transport.md) (one arc per accepted digit choice, with multiplicity). The following can be appended after construction of E:
```js
const n=E.length,A=E.map(row=>Array.from({length:n},(_,j)=>BigInt(row.filter(([,i])=>i===j).length)));
let X=A.map((r,i)=>r.map((_,j)=>BigInt(i===j))),cs=[1n],tr=[0n];
for(let k=1;k<=n;k++){
 X=X.map(row=>row.map((_,i)=>row.reduce((s,b,j)=>s+b*A[j][i],0n)));
 tr.push(X.reduce((s,row,i)=>s+row[i],0n));
 const v=cs.reduce((s,c,j)=>s+c*tr[k-j],0n);
 if(v%BigInt(k))throw Error("noninteger coefficient");
 cs.push(-v/BigInt(k));
}
const mul=(a,b)=>Array.from({length:a.length+b.length-1},(_,i)=>a.reduce((s,x,j)=>s+x*(b[i-j]??0n),0n));
let v=[1n,-3n,-2n];for(const b of [[1n,1n],[1n,-2n],...Array(4).fill([1n,-1n]),...Array(9).fill([1n,0n])])v=mul(v,b);
if(v.some((x,i)=>x!==cs[i]))throw Error("characteristic polynomial");
```
Fixed public Rule 126 only. The argument does not address Rule 30 or Gilbreath.
