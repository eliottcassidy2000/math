# Erased radical bands have a smaller sharp arity cost at odd primes

The [binary erasure theorem](https://github.com/eliottcassidy2000/math/blob/d7e817775bf3926150d8a7d39f9e1386b7c5f67a/research/artin_binary_radical_erasure_arity_sharp_cardinality_20261214.md) has a consecutive-band generalization to every prime. At odd p, erased depths cost less than their count would suggest: orbit dimension uses blocks of p−1 radical degrees.

Let E=(F_p)^r, and let X,Y be finite E-sets with equal total size. Suppose only the radical depths j through b, with j≥2, may differ. Define
$$
 n=\min\bigl(r,\lfloor b/(p-1)\rfloor\bigr),\qquad s=n-j+1.
$$
If s≤0, all radical ranks and all orbit-size counts already agree, without tuple reads. If s≥1, agreement on every tuple of at most **s+1** elements forces the orbit histograms to agree. This is sharp: all tuples of at most s elements can agree, while some tuple of s+1 elements and the global fixed count distinguish the sets. Among such sharp pairs the minimum common size is
$$
 p(p+1)^{j-1}\prod_{h=2}^s(p^h+1).
$$
These are arbitrary finite E-sets, not required to be transitive.

## Why characteristic p changes the dimension of the problem

Let O(t) be the signed orbit-size polynomial, with t^h for an orbit of size p^h. Write B(z)=1+z+⋯+z^(p−1). The graded augmentation space of that orbit has polynomial B(z)^h, since it is the regular module of the elementary abelian quotient associated with the stabilizer. Therefore
$$
 O(B(z))=(z-1)\sum_{u\ge1}\Delta R_u z^{u-1};
$$
the omitted constant term is zero because the ambient dimensions agree. This is the same squarefree-power starting point as the [integral precision-window calculation](https://github.com/eliottcassidy2000/math/blob/b7b379bfb02933db26865f613d1359b5355d05de/research/grassmann_integral_radical_bifiltration_and_precision_windows_20261214.md), now used as an inverse problem.

Because B(0)=1 and B'(0)=1, the order at z=0 is exactly the multiplicity of the root t=1 of O. Thus (t−1)^(j−1) divides O. Also O(p)=0, and deg O≤n because deg B=p−1. Conversely these conditions imply the required radical-rank support restriction. They give dimension max(0,s) for admissible orbit differences over Q before imposing tuple tests.

The uniformly averaged joint fixed count of an h-tuple is O(p^(1−h)), by independently hitting the stabilizer of an orbit of size p^u with probability p^(−u) at each return. The h=1 condition is automatic numerically, while each h≥2 adds a distinct root, different from p and 1. Thus through arity s+1 the total root multiplicity is n+1 and O must vanish. Agreement through s leaves only integer multiples of
$$
 W(t)=(t-p)(t-1)^{j-1}\prod_{h=2}^s(p^{h-1}t-1),
$$
which is primitive by Gauss's lemma. All its roots are positive, so its coefficients strictly alternate. Its positive and negative point masses are equal and each is |W(−p)|/2, yielding the lower bound in the statement.

## Pointwise attainment, not only agreement on average

On E₀=F_p^(s+1), give each subgroup H of codimension c the signed orbit multiplicity p μ(H,E₀)/p^c, where μ(H,E₀)=(−1)^c p^(c(c−1)/2) is the subspace Möbius value. These are integers since 1+c(c−1)/2−c≥0. The resulting virtual set has mark zero at every proper subgroup and mark p at E₀, by summing over H containing the probe subgroup. The Gaussian binomial product shows its orbit polynomial is (t−p)∏_(h=1)^s(p^(h−1)t−1), up to overall sign. For instance its coefficient of t^c before factoring is [s+1 choose c]_p(−1)^c p^(1+c(c−1)/2−c), which equals p times the corresponding coefficient of ∏_(i=0)^s(1−p^(i−1)t).

Take the external product with j−2 copies of “one free C_p orbit minus one fixed point.” Each multiplies the orbit polynomial by t−1 and leaves the small-arity vanishing property in the first factor intact. Stabilizers in these separate factors are direct products; signs agree within every orbit-size degree, because the polynomial in each factor has alternating coefficients. Thus no cancellation is lost on taking positive and negative parts, and the common size is exactly |W(−p)|/2. Its ambient rank n fits in E via an elementary abelian quotient. The full fixed count differs because W(0)≠0, and an s+1 tuple with nonzero difference exists because its average is nonzero.

The nonzero rank differences run from depth j through (p−1)n. Indeed W(B(z))/(z−1) has a positive coefficient at every degree from j−1 to (p−1)n−1: (B−1)/z and (B−p)/(z−1) both have all positive coefficients, as do the remaining factors p^(h−1)B−1. Any leftover allowed depths at the top are simply forced zero.

For example at p=3 and j=2, omitting only depths 2 and 3 hides nothing, but omitting depths 2 through 4 can hide a difference from every **single-return** test. The sharp pair has 12 points: a regular nine-orbit plus three fixed points versus the four three-point orbits from the four index-three subgroups. Omitting depths 2 through 6 needs at most triple tests, and the sharp pair blind to every pair test has 120 points. This is a finite marked comparison, not a construction over rational primes.

The replay checks 168 cases of the orbit polynomial, radical support, lower bound, and unscaled Möbius attainment.

```javascript
function test(){
 let cases=0,ones=[];
 const mul=(a,b)=>{let x=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)x[i+j]+=a[i]*b[j];return x;};
 const g=(n,k,p)=>{let a=1n,b=1n;for(let i=0;i<k;i++){a*=p**BigInt(n-i)-1n;b*=p**BigInt(k-i)-1n;}return a/b;};
 const ev=(a,x)=>a.reduceRight((s,v)=>s*x+v,0n);
 for(const pn of [2,3,5,7])for(let j=2;j<=7;j++)for(let K=1;K<=7;K++){
  const p=BigInt(pn),rank=j+K-1;
  let R=[-p,1n];
  for(let i=0;i<j-1;i++)R=mul(R,[-1n,1n]);
  for(let s=2;s<=K;s++)R=mul(R,[-1n,p**BigInt(s-1)]);
  const B=Array(pn).fill(1n);
  let Q=[0n],Bk=[1n];
  for(const v of R){Bk.forEach((x,i)=>Q[i]=(Q[i]||0n)+x*v);Bk=mul(Bk,B);}
  let tail=0n;
  for(let d=Q.length-1;d>=0;d--){tail+=Q[d];if(d<j?tail!==0n:tail===0n)throw Error("erasure band");}
  if(tail)throw Error("same dimension");
  const N=R.reduce((s,x,i)=>s+(x>0n?x:0n)*p**BigInt(i),0n);
  let expect=p*(p+1n)**BigInt(j-1);
  for(let s=2;s<=K;s++)expect*=p**BigInt(s)+1n;
  if(N!==expect||ev(R,p)!==0n)throw Error("size");
  let M=[];
  for(let c=0;c<=K+1;c++){
   const power=1+c*(c-1)/2-c;
   M.push(g(K+1,c,p)*(c%2?-1n:1n)*p**BigInt(power));
  }
  for(let e=0;e<j-2;e++)M=mul(M,[-1n,1n]);
  if(!R.every((v,i)=>M[i]===v||M[i]===-v)||!(M.every((v,i)=>v===R[i])||M.every((v,i)=>v===-R[i])))throw Error("Möbius realization");
  if(pn===3&&j===2&&K<=3)ones.push([K,rank,String(N)]);
  cases++;
 }
 return {cases,ones};
}
console.log(test());
```
