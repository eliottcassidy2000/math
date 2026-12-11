# A sharper tournament barrier: the two-sided (24,24) address needs order at least 566

**Proved finite-exact.** In the inward two-sided address bank of the 16-visible-digit ordinary Collatz fork, no tournament of order less than **566** can realize any address at past and future weights 24. This improves the previous lower order 535 without changing the address bank, the least compatible integer, or the compiler. It does not assert realization at 566.

## Count with a universal endpoint, not independently swappable pairs

Use [Alon's permanent method for tournament Hamilton paths](https://web.math.princeton.edu/~nalon/PDFS/hamilton.pdf). Given a tournament on \(n\) vertices, adjoin one vertex with both arcs to every old vertex and no loop. In the augmented directed graph, the added vertex turns each directed Hamilton path into a different directed Hamilton cycle, with no rotational ambiguity because the start is marked. The adjacency permanent also counts non-Hamiltonian cycle covers, so it upper bounds the paths. The new row has sum \(n\); the \(n\) old rows have degree sum \(n(n+1)/2\), each at least one. Apply Brégman's permanent bound, keeping the special row separate.

For \(g(r)=\log(r!)/r\), the discrete increments decrease. Indeed put \(A_r=\log(r+1)-g(r)=r^{-1}\sum_{j=1}^r\log((r+1)/j)\). The inequality \(\log x\ge1-1/x\) gives \(A_r\ge1/2\), while \(g(r+1)-g(r)=A_r/(r+1)\) and \(A_{r+1}=\frac{r}{r+1}A_r+\log((r+2)/(r+1))\). The desired decrease follows from \(\log((r+2)/(r+1))\le1/(r+1)\le2A_r/(r+1)\). Balancing the old row sums therefore maximizes the product bound over the possibly larger set of degree lists with their sum. Write \(k=\lfloor(n+1)/2\rfloor,\ j=\lceil(n+1)/2\rceil\). In both parities the resulting bound is
\[
 H(T)\ \le\ C_n=\frac{(n!)^{1/n}k!\,j!}{(j!)^{1/j}}.
\]
For odd \(n=2k-1\) all \(n\) old rows contribute \((k!)^{n/k}=(k!)^2/(k!)^{1/k}\); for even \(n=2k\) there are \(k\) rows of each degree and their contribution is \(k!(k+1)!/((k+1)!)^{1/(k+1)}\). None of these cycle-cover bounds implies existence of an extremal tournament at its ceiling.

## Checked order thresholds, never using floating-point logarithms

Use the least-positive integers supplied by the [two-sided meet-in-the-middle replay](hardy_collatz_two_sided_least_height_obstruction_20261211.md). For each threshold \(n_0\) below, integer-root bracketing gives \(C_{n_0-1}\) below the minimum, and \(C_{n_0}\) at or above it. Exclusion at \(n_0-1\) propagates to smaller orders by adjoining sinks: each directed Hamilton path extends uniquely through the new sink, so the Hamilton-path count is unchanged. The right column is only the first order not ruled out by this comparison.

| Past | Future | Paired-position bound | Permanent bound |
|---:|---:|---:|---:|
| 0 | 0 | 20 | 21 |
| 1 | 1 | 54 | 58 |
| 2 | 2 | 82 | 88 |
| 3 | 3 | 108 | 115 |
| 4 | 4 | 133 | 142 |
| 8 | 8 | 222 | 237 |
| 12 | 12 | 306 | 325 |
| 16 | 16 | 385 | 408 |
| 20 | 20 | 461 | 489 |
| 24 | 24 | 535 | **566** |
| 24 | 0 | 339 | 360 |
| 0 | 24 | 272 | 289 |
| 16 | 24 | 451 | 478 |
| 24 | 16 | 472 | 500 |

At \((24,24)\), the upper integer bracket at order 565 starts \(282942259388\ldots\) and has 1146 digits; the minimum address starts \(470452653208880\ldots\) and has 1148 digits. This calculation uses only the scalar height of the minimum. In particular it does not exploit the many unused integers between addresses, or any modular obstructions specific to Hamilton counts.

For exact reproduction, keep the original replay down to (but not including) its declaration of \(\mathtt{p=residues(24,\dots)}\), and append this adapter. Rounding the lower envelope down is harmless; \(H(T)\) is integer so rounding down the upper envelope is valid too.

~~~js
const F=[1n];
for(let n=1;n<=566;n++) F[n]=F[n-1]*BigInt(n);
function roots(n){
  let lo=1,hi=n+1;
  while(hi-lo>1){const m=(lo+hi)>>1;
    if(BigInt(m)**BigInt(n)<=F[n])lo=m;else hi=m;}
  const a=BigInt(lo);
  return [a,a**BigInt(n)===F[n]?a:BigInt(hi)];
}
function cap(n){
 const k=(n+1)>>1,j=(n+2)>>1;
 const [ln,un]=roots(n),[lj,uj]=roots(j);
 return [ln*F[k]*F[j]/uj,un*F[k]*F[j]/lj];
}
const p=residues(24,A,B,-K),f=residues(24,B,A,K);
for(const [u,v,n] of [[0,0,21],[1,1,58],[2,2,88],[3,3,115],[4,4,142],
  [8,8,237],[12,12,325],[16,16,408],[20,20,489],[24,24,566],
  [24,0,360],[0,24,289],[16,24,478],[24,16,500]]){
 const N=BigInt(find(u,v,p,f,false)[1]);
 if(cap(n-1)[1]>=N||cap(n)[0]<N)throw Error("order bracket "+u+","+v);
 console.log(u,v,n);
}
~~~
