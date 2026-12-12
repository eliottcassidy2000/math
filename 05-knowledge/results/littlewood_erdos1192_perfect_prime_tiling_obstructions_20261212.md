# Two exact-tiling obstructions for Erdős #1192

The [all-orders problem](https://conjectures.io/problems/erdos1192-erdos-1192) asks for eventual $r$-fold coverage by one set with linear square representation energy. Two tempting balanced finite constructions fail for different reasons. These are obstructions to specified constructions, not a proof or refutation of the conjecture.

## 1. No perfect prime-field tiling by independently transformed moment curves

Fix $r\ge2$ and a prime $p\ge2r+1$. Let each of $r$ factors in $\mathbb F_p^r$ be an arbitrary invertible affine image of $(u,u^2,\ldots,u^r)$, $u\in\mathbb F_p$. Their mixed sum cannot cover the whole space. Since the domain and codomain both have size $p^r$, coverage would mean every fiber has size one. This rules out perfect finite-field covers even when degree orders or coordinates vary independently between the factors; it does not use birationality.

For every nonzero dual character, Fourier transforming the putative constant convolution forces one factor to vanish. A size-$p$ factor has zero transform precisely when its projection onto the character's linear functional is a permutation of $\mathbb F_p$: its residue multiplicity polynomial vanishes at a primitive $p$th root, so it is a scalar multiple of $1+X+\cdots+X^{p-1}$, and its coefficient sum is $p$.

For one affine moment curve, the nonzero dual directions correspond to nonzero coefficient vectors of polynomials of degree at most $r$ (constant ignored). For degree $d\ge2$, take $k=\lceil(p-1)/d\rceil$ and $\ell=dk-(p-1)$. Here $0<k<p-1$ and $dk<2(p-1)$. For a permutation polynomial the sum of $f(u)^k$ is zero in the field, so the coefficient of $X^{p-1}$ in $f(X)^k$ vanishes. If $\ell=0$, its value $a_d^k$ is nonzero. Otherwise it contains $a_{d-\ell}$ exactly linearly with nonzero coefficient $k a_d^{k-1}$: that term alone consumes the whole degree deficit. All other contributing terms depend on higher coefficients. There are at most $(p-1)p^{d-2}$ choices in degree $d$, and $p-1$ linear choices. The entire zero set therefore has size at most $p^{r-1}+p-2$, and $r$ such sets cannot cover $p^r-1$ directions for $p\ge2r+1$.

This complements the [triangular cubic rational-inverse obstruction](littlewood_erdos1192_triangular_cubic_inverse_obstruction_20261211.md) and the [translated-moment label bottleneck](conjectures_io_moment_curve_sidon_bottlenecks_20261129/README.md). It does not yet give a positive-density hole set or rule out a bounded union of different mixed maps.

## 2. A perfect cyclic prime-power tiling necessarily has a high-energy color

Let $r$ factors of size $p$ cover $\mathbb Z/p^r$ with unique mixed sums. At the primitive character one factor must vanish. Its indicator polynomial in degree less than $p^r$ is divisible by
\[
\Phi_{p^r}(X)=1+X^{p^{r-1}}+\cdots+X^{(p-1)p^{r-1}}.
\]
The quotient has degree less than $p^{r-1}$, so every coefficient fiber modulo $p^{r-1}$ is constant. A $0/1$ factor of cardinality $p$ must therefore be one full coset of the subgroup of order $p$.

Now lift those factors as actual nonnegative integers bounded by $C p^r$, for a fixed $C$. All $r$-fold sums *within that one factor* lie in one residue class modulo $p^{r-1}$, in a range of length at most $rCp^r$. Their support has size $O_{C,r}(p)$, so Cauchy–Schwarz gives homogeneous square energy $\Omega_{C,r}(p^{2r-1})$ from $p^r$ ordered tuples, even after an $(r!)^2$ adjustment for unordered counts. A set that retained these factors as $p\to\infty$ could not have linear square energy. Nonlinear choices of the integer lifts do not avoid this obstruction. Unlike the first construction, mixed cover here works; it is the homogeneous energy that fails.

## Replay

This exact check reads all nonconstant scalar projections for degrees 2–4 at seven small primes, and checks the conclusion for normalized perfect cyclic tilings in three small models.

```js
let projectionCases=0,tilings=0;
for(const p of [5,7,11,13,17,19,23]) for(let r=2;r<=4;r++){
 let good=0;
 for(let v=1;v<p**r;v++){
  let u=v,a=[];for(let j=0;j<r;j++){a.push(u%p);u=Math.floor(u/p);}
  const seen=new Set();
  for(let x=0;x<p;x++){let f=0;for(let j=r-1;j>=0;j--)f=(f+a[j])*x%p;seen.add(f);}
  if(seen.size===p)good++;
 }
 if(r*good>=p**r-1)throw Error('zero sets may cover');
 projectionCases++;
}
for(const [p,r] of [[2,3],[2,4],[3,2]]){
 const N=p**r,A=[];
 function subsets(x,S){if(S.length===p){A.push(S);return;}
  for(let y=x;y<=N-(p-S.length);y++)subsets(y+1,[...S,y]);}
 subsets(1,[0]);
 function extend(C,S,start){
  if(C.length===r){tilings++;if(!C.some(B=>B.every(y=>y%(N/p)===0)))throw Error('missing coset');return;}
  for(let i=start;i<A.length;i++){
   const T=new Set();for(const x of S)for(const y of A[i])T.add((x+y)%N);
   if(T.size===S.length*p)extend([...C,A[i]],[...T],i+1);
  }
 }
 extend([],[0],0);
}
console.log({projectionCases,tilings}); // 21, 81
```
