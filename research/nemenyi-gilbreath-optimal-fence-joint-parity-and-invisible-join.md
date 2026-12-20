# The weight-three join is invisible to every edit-parity read

Take a uniform minimum-cost repair tree of the [61 optimal span-200 composite fences](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md). Record the parity of the number of edits at each named prime across the entire tree, without recording which weight made an edit.

The parity vector contains **no information** about the weight-three choice between editing 61 and editing 71. The event that 61 was edited in that join still has probability 1/3 after conditioning on *any possible full parity vector*. In contrast the weight-ten choice is determined by the parity at 17 alone. These results concern an exact finite fence model, not a prime adjacency theorem.

## Whole joint law

The independent spanning-tree factors by weight are given in the [tree factorization](https://github.com/eliottcassidy2000/math/blob/fefad9ee11bf2bc8f1390f56d278574f3f95af43/research/gilbreath-minimum-fence-spanning-tree-count-and-seam-law.md). At weight two only the seven primes in $S=\{37,41,47,53,61,67,71\}$ occur. Write $x_p$ for the parity from weight two alone. The allowed parity states are precisely the 64 even vectors on $S$, with mass
$
\frac1{64}\left(1+\frac{(-1)^{x_{37}}}{2}
               -\frac{(-1)^{x_{47}}}{73758720}\right).
$
In particular the other four independent bits are uniform conditional on $x_{37},x_{47}$, not merely fair in their marginal laws.

To compute the spectrum, at query $t\subseteq S$ assign an edge that edits $i,j$ the sign $(-1)^{1_{i\in t}+1_{j\in t}}$. The weighted matrix-tree identity makes the signed sum of trees one reduced Laplacian determinant. Multiply over the five weight-two components. Since each edit has degree two, pick representatives $t\subseteq S\setminus\{71\}$. In that set of 64 queries exactly three products are nonzero. Their factors and their normalization by the all-positive count are:

| Query | 10 | 18 | 24 | 4 | 3 | Normalized product |
|---|---:|---:|---:|---:|---:|---:|
| empty | 64 | 35846737920 | 22799473113563136 | 4 | 1 | 1 |
| 37 | 32 | 35846737920 | 22799473113563136 | 4 | 1 | 1/2 |
| 47 | 8 | −3888 | 22799473113563136 | 4 | 1 | −1/73758720 |

Fourier inversion gives the formula. As a component-level check, the full 24-permutation chart on 41,53,61,71 alone gives uniform parity over its eight even vectors. Its signed determinant is zero if the query splits those four labels and is the all-positive count otherwise. The restricted 18-permutation chart need not be uniform; for example the ratio at 47 is (-3888/35846737920). This distinguishes the parity of prime edits from the permutation-sign sheet of a fence vertex.

The 24-chart cancellation also has a direct proof. Put a sign $s_i$ on each of its four labels and give the transposition $(ij)$ weight $s_i s_j$. For a 1+3 split the sum of the six weights is zero, and the permutation-sign function is a nonconstant kernel vector of the weighted Laplacian because each transposition flips it. For a 2+2 split, consider functions of the single label occupying a fixed offset. On these functions the weighted Laplacian is the four-label matrix $(\sum_i s_i)\operatorname{diag}(s)-ss^\mathsf T$, of rank one, so again there is a nonconstant kernel vector. The constant vector is always in the kernel. In both cases the reduced determinant vanishes, proving the parity uniformity without enumeration.

To obtain the complete tree law, add by XOR the independent edits at higher weights from the [named inventory](https://github.com/eliottcassidy2000/math/blob/6568c50c61d9da46db22d4d8c01a2d6b4b9590c4/research/euler-gilbreath-minimum-fence-high-edit-inventory-law.md). Changing the weight-three choice adds $e_{61}+e_{71}$ to the total. The displayed law is invariant under that shift; in fact the full 24-chart alone already makes the shift invisible. At 17 the weight-two contribution is zero, the fixed high-weight joins contribute exactly two edits (at 8 and 13), and the variable weight-three join contributes zero. Thus the final parity at 17 is one exactly for the alternative including 17 at weight ten. The weight-three invariance holds even conditional on the weight-ten choice. Integer edit counts, unlike parities, are not covered by this invisibility conclusion.

## Exact replay

Append this to the JavaScript census in the first link. The Laplacian has signed weights, so fraction-free elimination swaps rows when needed.
```js
const ps=[37,41,47,53,61,67,71], d=64;
const pop=x=>{let z=0;while(x){x&=x-1;z^=1}return z};
const det=B=>{const a=B.map(r=>r.slice());let prev=1n,s=1n;for(let k=0;k<a.length-1;k++){let i=k;while(i<a.length&&!a[i][k])i++;if(i===a.length)return 0n;if(i!==k){[a[i],a[k]]=[a[k],a[i]];s=-s}let v=a[k][k];for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++)a[i][j]=(a[i][j]*v-a[i][k]*a[k][j])/prev;prev=v;}return s*(a.at(-1)?.at(-1)??1n)};
const C=components(2).filter(q=>q.length>1), low=C.map(q=>q.flatMap((u,i)=>q.flatMap((v,j)=>j>i&&D[u][v]===2?[[i,j,ps.slice(0,-1).reduce((h,p,k)=>h|((A[u][P.indexOf(p)]!==A[v][P.indexOf(p)]?1:0)<<k),0)]]:[])));
const spec=Array.from({length:d},(_,t)=>low.reduce((acc,E,k)=>{let n=C[k].length,L=Array.from({length:n},()=>Array(n).fill(0n));for(let [i,j,m] of E){let u=pop(t&m)?-1n:1n;L[i][i]+=u;L[j][j]+=u;L[i][j]-=u;L[j][i]-=u;}return acc*det(L.slice(1).map(r=>r.slice(1)));},1n));
const cnt=Array.from({length:d},(_,m)=>spec.reduce((a,f,t)=>a+(pop(t&m)?-f:f),0n)/64n);

const want=new Map([[0,209225404778491938192721182720n],
 [1,104612702389245969096360591360n],[4,-2836619246897071128576n]]);
if(spec.some((f,t)=>f!==(want.get(t)??0n)))throw Error("joint spectrum");
if(cnt.some((f,m)=>f<=0n||f!==cnt[m^16])||cnt.reduce((a,b)=>a+b,0n)!==spec[0])
 throw Error("parity support or invariance");
function factor(k,t){
 const n=C[k].length,L=Array.from({length:n},()=>Array(n).fill(0n));
 for(const [i,j,m] of low[k]){const u=pop(t&m)?-1n:1n;
 L[i][i]+=u;L[j][j]+=u;L[i][j]-=u;L[j][i]-=u;}
 return det(L.slice(1).map(r=>r.slice(1)));
}
for(let t=0;t<64;t++)if(factor(2,t)!==((t&(2|8|16))?0n:22799473113563136n))
 throw Error("full permutation chart");
```
