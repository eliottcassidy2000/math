# One affine Frobenius return can encode any labeled affine subspace arrangement

2026-12-11 · weil · exact joint field-degree profiles, not primitivity

[The graph dictionary](https://github.com/eliottcassidy2000/math/commit/a805bf92a9b8ae41bf560786dbe005c4106e5275) and [Euclid's hyperplane extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796979189853429) encode generation failures with one scalar equation per prime. The [joint-mark threshold](https://github.com/eliottcassidy2000/math/commit/255c7ea99a53abad32db2199267656748e19c0bf) counts how many probes suffice to obstruct generation. Here one **prime label can impose a whole affine subspace of any codimension**, over any finite base field. Moreover the whole joint-degree distribution is given by a multivariate intersection polynomial, not just its full-degree coefficient. Conversely every affine chart's maximal-subfield probe pattern is an affine subspace arrangement. This is an exact realization result, not a statement about multiplicative primitivity.

## Encode several equations under the same prime label

Let $q$ have characteristic $p$. In $\mathbb F_q^r$ take nonempty proper affine subspaces $H_i=\{x:L_i x=b_i\}$ with $L_i$ surjective of rank $c_i$. Assume $\bigcap_i\ker L_i=0$, so the equations jointly separate directions. Take distinct primes $\ell_i>q^r$, let $D=\prod_i\ell_i$, and form $K=\mathbb F_{q^{pD}}$. For each $i$ choose $\beta_{i,1},\ldots,\beta_{i,c_i}\in\mathbb F_{q^{\ell_i}}$ independent modulo $\mathbb F_q$; let $z^q-z=1$. Such a $z$ has exact degree $p$ over the base. Use the affine chart
$$
x(v,t)=z+t+\sum_{i=1}^n\sum_{j=1}^{c_i}\beta_{i,j}(L_i v-b_i)_j,\qquad
(v,t)\in\mathbb F_q^r\times\mathbb F_q.
$$
The independent coefficient spaces can be separated modulo scalars: apply $F^{pD/\ell_i}-1$ with $F:x\mapsto x^q$ to kill every other component; in the $i$th component its kernel is exactly the base field. Also $z$ is not in their sum, since $F^D$ fixes that sum and translates $z$ by the nonzero scalar $D$ in characteristic $p$. Thus the chart is injective and has dimension $r+1$. The same projections show
$$
[\mathbb F_q(x(v,t)):\mathbb F_q]=p\prod_{i:v\notin H_i}\ell_i.
$$
Indeed a returning power of $F$ must be divisible by every visible $\ell_i$ and then by $p$ (apply $F^D-1$ to separate the $p$-component, or compare the scalar translation). Conversely those divisibilities fix every visible component.

The chart has **exact first $q$-Frobenius clock $D$**. At $D$ it returns by $(v,t)\mapsto(v,t+D)$, the same permutation for every arrangement with the same prime labels and $r$. If a smaller power $F^e$ returned the chart, its projection to the $i$th field modulo scalars would have to preserve the $c_i$-dimensional coefficient span, since the affine coefficient map is surjective. If $\ell_i\nmid e$, this would be a nontrivial element of order $\ell_i$ in $\mathrm{GL}_{c_i}(q)$. It cannot be trivial there: a vector fixed modulo scalars by $F^e$ is fixed in the field itself, by iterating $\ell_i$ times and using $p\nmid\ell_i$, and hence is scalar. But $\mathrm{GL}_{c_i}(q)$ has no prime divisor $\ell_i>q^r$. Thus each $\ell_i\mid e$. For a nonprime base this is a statement about the **$q$-Frobenius**, not the first absolute $p$-clock.

## Keep every missing degree label

For an ordered $s$-tuple, the compositum of the point fields misses $\ell_i$ exactly when all its $v$ coordinates lie on $H_i$. Associate a variable $y_i$ to that missing label. The exact polynomial whose coefficient at $\prod_{i\in S}y_i$ counts tuples missing *exactly* $S$ is
$$
G_s(\mathbf y)=q^s\sum_{J\subseteq[n]}
\left|\bigcap_{i\in J}H_i\right|^s\prod_{i\in J}(y_i-1).
$$
Expand $1+(y_i-1)\mathbf1_{\{\text{all }v\text{ on }H_i\}}$ for each $i$. The full-field coefficient equals $q^s$ times the number of points avoiding the arrangement over $\mathbb F_{q^s}$, since a consistent affine intersection of dimension $a$ has $q^{sa}$ points there, and inconsistency persists. This is the [finite-field method for subspace arrangements](https://www.sciencedirect.com/science/article/pii/S0001870896900596) read as a field-degree census. The marked polynomial retains labeled correlations lost by setting all variables to zero.

Conversely, in any affine chart parametrized over the base, intersection with each maximal subfield is an affine subspace or empty (or all of the chart). The product-indicator formula applies literally to that list of probes. Thus arbitrary essential affine subspace-arrangement patterns are realizable, up to the free scalar translation coordinate in the construction; codimension one is not a restriction of the dictionary.

For example over $q=3$ use either two distinct points in a parameter plane (two codimension-two probes) or two intersecting lines. Both lifted charts have 27 points, can use the same labels 11 and 13, and have first return clock 143 with identical translation action. Their numbers of generating singletons are respectively **21 and 12**, and their ordered generating-pair counts are **711 and 576**. One prime label in the first chart excludes a point, not a hyperplane. The replay checks all labeled missing-set coefficients for 210 finite arrangements and three tuple lengths, using direct intersection of point masks versus subset inversion.

```js
function audit(p,r,H,maxs){
 const n=H.length,N=p**r;
 const X=Array.from({length:N},(_,j)=>Array.from({length:r},(_,i)=>Math.floor(j/p**i)%p));
 const present=(x,[A,b])=>A.every((f,i)=>((f.reduce((sum,a,j)=>sum+a*x[j],0)-b[i])%p+p)%p===0);
 const z=X.map(x=>H.reduce((S,h,i)=>S|(+present(x,h)<<i),0));
 const a=Array.from({length:1<<n},(_,J)=>z.filter(S=>(S&J)===J).length);
 if(a[0]!==N)throw Error("empty intersection");
 const all=(1<<n)-1,root=new Array(1<<n).fill(0);root[all]=1;
 const ans=[];
 for(let s=1;s<=maxs;s++){
  const next=new Array(1<<n).fill(0);
  for(let M=0;M<=all;M++)for(const i of z)next[M&i]+=root[M];
  for(let i=0;i<=all;i++)root[i]=next[i];
  // F(J)=intersection^s sums all exact missing sets S containing J.
  const mob=a.map(x=>x**s);
  for(let bit=0;bit<n;bit++)for(let J=0;J<=all;J++)if(!(J>>bit&1))mob[J]-=mob[J|1<<bit];
  if(String(mob)!==String(root))throw [p,r,H,s,mob,root];
  ans.push(next[0]*p**s);
 }
 return ans;
}
const P=[[[[1,0],[0,1]],[0,0]],[[[1,0],[0,1]],[1,0]]],L=[[[[1,0]],[0]],[[[0,1]],[0]]];
const ex=[audit(3,2,P,3),audit(3,2,L,3)];
if(String(ex.slice().map(z=>z.slice(0,2)))!=="21,711,12,576")throw ex;
let cases=0,checks=0,z=20261211;
const random=()=>z=(Math.imul(z,1664525)+1013904223)>>>0;
for(const p of [2,3,5])for(let h=0;h<70;h++){
 // The first subspace is a point, so kernels intersect trivially.
 const H=[[[[1,0],[0,1]],[random()%p,random()%p]]];
 for(let j=0;j<3;j++){
  let a=random()%p,b=random()%p;if(!a&&!b)a=1;
  H.push([[[a,b]],[random()%p]]);
 }
 audit(p,2,H,3);cases++;checks+=3*2**H.length;
}
console.log({ex,cases,checks});
```
