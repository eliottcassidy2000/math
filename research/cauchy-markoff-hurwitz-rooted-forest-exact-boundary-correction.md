# Exact affine boundary corrections for rooted-forest triangular equations

The [Abdón–Oliveira–Capaverde–Pérez–Privitelli preprint](https://arxiv.org/html/2612.27711v1) transfers point counts on the torus between triangular and Markoff–Hurwitz equations. Here is an exact correction for the missing affine boundary in the permutation-exponent sector. It also works when the full triangular chain of supports is replaced by any rooted forest. The proof is about counting zeros on coordinate strata, not solving group problems.

Let T be a rooted forest on n marked vertices. In monomial M_v use x_v to an exponent coprime to q−1, and include each strict ancestor of v to an arbitrary positive exponent; no other variables occur. Take
```
F(x)= a + Σ_v a_v M_v(x) − b∏_v x_v^(w_v),
```
where a and all a_v are nonzero and all w_v>0 (the mixed term may be omitted). In the diagonal comparison use only the own-variable powers with the same permutation-exponent property; any mixed term again has full support.

For each tree define a signed boundary count recursively:
```
sigma(T) = q^(|T|−1) − ∏_{C child tree of the root} sigma(C),
sigma(forest) = product over its trees.
```
The empty child product is one, so a one-vertex tree has sigma=0. Then
```
N_boundary(diagonal) − N_boundary(forest) = sigma(forest)/q.
```
In particular, if a separate torus equivalence matches the two polynomials on units, this is exactly the difference of their **affine** zero counts. No assumption on the mixed coefficient is used for the boundary identity.

## Why the forest recurrence is exact

On a stratum with nonzero variable set S, the active monomials are the vertices I(S) for which the whole ancestor path from the root lies in S. Topological substitution on I(S) is bijective on unit values: once its ancestors are assigned, each own-variable permutation power assigns that monomial a unique unit preimage. The other coordinates in S have (q−1) choices each and occur in no surviving monomial. The mixed term vanishes on every proper stratum.

If m=|I(S)|, the number of ways that m nonzero terms sum to the prescribed nonzero value −a is
```
A_m = [(q−1)^m − (−1)^m]/q.
```
For example, A_0=0 and A_(m+1)=(q−1)^m−A_m, since the last term is forced and is disallowed precisely when the first m already sum to the target. Multiplication by each nonzero coefficient permutes unit values. The stratum therefore contributes
```
[(q−1)^|S| − (q−1)^(|S|−|I(S)|)(−1)^|I(S)|]/q.
```
The first sum over all S is q^n; the second is sigma. If the root is absent, no monomial in its tree is active and the remaining variables contribute q^(|T|−1) to the second sum. If the root is present, its sign is minus and the child factors multiply. For the diagonal comparison every vertex is its own root, so the second sum vanishes. The full-unit strata have equal *signed boundary-expression terms*, (−1)^n; removing these terms from both weighted sums leaves the displayed identity. This removal is just an algebraic device; the actual mixed terms on the torus need not agree.

## Chain, branching and numerical checks

For a chain of n vertices the correction is
```
(q^(n−1)+(−1)^n)/(q+1).
```
For a connected tree on n≥3 vertices the correction lies between q^(n−2)−q^(n−3) and q^(n−2), both attained. The upper endpoint occurs if the root has a leaf child. For the lower endpoint, take a root with one child that itself has a leaf child. To see the lower bound, every child tree's sigma is nonnegative and at most q^(|C|−1); the product for k≥1 children is at most q^(n−1−k)≤q^(n−2). A forest with an isolated singleton has zero correction even when other components have a large defect. The chain at q=2 gives the Jacobsthal recurrence. This is the tree-side counterpart of retaining named support strata rather than quoting one unit-torus count.

The following brute check covers every increasing-label rooted forest up to four vertices at q=3,5,7. Both equations have a full-support mixed term, although only their proper strata are counted.
```js
for(const q of [3,5,7])for(let n=1;n<=4;n++){
 function each(parent=[]){
  if(parent.length<n){for(let p=-1;p<parent.length;p++)each([...parent,p]);return;}
  const kids=Array.from({length:n},()=>[]);
  for(let j=0;j<n;j++)if(parent[j]>=0)kids[parent[j]].push(j);
  function read(j){
   const C=kids[j].map(read),size=1+C.reduce((s,x)=>s+x[0],0);
   return [size,q**(size-1)-C.reduce((s,x)=>s*x[1],1)];
  }
  let sigma=1;
  for(let j=0;j<n;j++)if(parent[j]<0)sigma*=read(j)[1];
  let D=0,F=0;
  for(let code=0;code<q**n;code++){
   let u=code,x=[];for(let j=0;j<n;j++){x.push(u%q);u=Math.floor(u/q);}
   if(x.every(Boolean))continue;
   let f=1,d=1;
   for(let j=0;j<n;j++){
    let v=x[j]**(q-2),w=v;
    for(let k=parent[j];k>=0;k=parent[k])w=w*x[k]%q;
    d+=(1+j%(q-1))*v;f+=(1+j%(q-1))*w;
   }
   D+=+(d%q===0);F+=+(f%q===0);
  }
  if(q*(D-F)!==sigma)throw Error(JSON.stringify([q,parent,D,F,sigma]));
 }
 each();
}
```

## Named one- and two-zero strata reconstruct the forest

For q>2, the single total boundary correction can hide most of the shape, but a small named bank recovers it. Let V be the complete label set, and let B_S be the actual count on the exact stratum with nonzero set S, for each S obtained by zeroing one or two named variables. From the count formula,
```
|(q−1)^|S| − q B_S| = (q−1)^(|S|−|I(S)|).
```
The exponent is uniquely identified by the integer magnitude because q−1>1. For a zero at i, the excluded vertices form its descendant set D_i including i, so |D_i|=n−|I(V\\{i})|. For zeros at i,j the exclusion is D_i∪D_j. Subtraction therefore recovers |D_i∩D_j|. Descendant sets in a rooted forest are laminar: they are disjoint for incomparable marks and properly nested for distinct comparable marks. Consequently a positive intersection detects comparability and the larger descendant size identifies the ancestor. The covering relations of this recovered order are exactly the tree edges. The `n+binom(n,2)` named counts determine the entire marked forest, without using the torus count or the mixed coefficient.

Over q=2, this magnitude collapses to one and the same small bank only reads parity. The complete named bank still works: from every proper S recover |I(S)| mod 2, fill in the already known full-set parity n mod 2, and take the Boolean-lattice Möbius transform over F₂. Its nonzero supports are exactly the root-to-vertex paths (they are all distinct). A path P is the unique path for vertex i precisely when it is the smallest recovered path containing i, so these supports again determine the marked forest. This last statement does not say that the full bank is optimal.
