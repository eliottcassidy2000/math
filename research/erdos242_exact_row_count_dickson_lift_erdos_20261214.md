# Conditional lift of an entire Erdős–Straus count vector

**Local admissibility is proved; infinitude is conditional on Dickson.** Take any fixed distinct positive residuals \(a_1,\ldots,a_s\equiv3\bmod4\), prime or composite. Let a seed prime \(p_0\equiv1\bmod4\) satisfy \(p_0>s+1\) and \(\max_i a_i<p_0\). Put \(K_i=(p_0+a_i)/4\), and let \(C_i(p_0)\) count unordered decompositions containing \(K_i\). Fix any progression modulus \(M\) coprime to \(p_0\), with \(4\mid M\), and any nonnegative exponents \(e_i\).

There is an explicitly admissible family of \(s+1\) pairwise nonproportional affine-linear forms such that for all sufficiently large simultaneous prime outputs \(p\equiv p_0\bmod M\), the count at residual \(a_i\) is **exactly \(3(2e_i+1)C_i(p_0)\)**. Each multiplier can be chosen independently. The family preserves zero counts, all support decisions, and the first successful residual when the lower residuals were included. It is not necessary to replace a mixed failing box by an all-square one.

The construction is the [rooted continuation principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md) applied to the signed valuation fiber: keep the input target and all seed factors, and only enlarge the residue-one part of the fiber. [Green–Tao](https://annals.math.princeton.edu/2010/171-3/p08) describes the general Dickson setting; the single-variable tuples used here are not covered by their nondegenerate finite-complexity theorem. This complements the [fixed-bank common blind phase](https://github.com/eliottcassidy2000/math/commit/b681b88fcd74c58e1da0bbedf037f15234374fe9) and preserves multiplicities as in the [signed count theorem](https://github.com/eliottcassidy2000/math/commit/d42384711e2dd14bcda82e727b81c14c54a397d5).

## Build and check the one-variable prime tuple

Let B be a multiple of M, of every \(a_i\) and \(4K_i\), and of all primes at most s+1, using no prime factor \(p_0\). This is possible because each \(K_i<p_0\). Set \(D_0=B\operatorname{rad}(B)\). Choose distinct fresh primes \(\ell_i\equiv1\bmod a_i\) for rows with \(e_i>0\), each beyond all port differences and not dividing \(p_0B\). Dirichlet's theorem supplies them. For \(e_i=0\) omit the prime and read \(\ell_i^{e_i}=1\). Impose
\[
 p\equiv p_0\bmod D_0,\quad
 p\equiv-a_i+\ell_i^{e_i}\bmod\ell_i^{e_i+1}\quad(e_i>0).
\]
These independent congruences give a progression \(p=P+Dt\), where \(D=D_0\prod_{i:e_i>0}\ell_i^{e_i+1}\). The forms are \(p(t)=P+Dt\) and
\[
 L_i(t)=\frac{p(t)+a_i}{4K_i\ell_i^{e_i}}.
\]
They have integer coefficients, positive slopes, and are pairwise nonproportional because their unnormalized offsets (including zero) are distinct.

If a prime \(r\mid D_0\), then \(p(t)\) is a unit mod r and \((p(t)+a_i)/(4K_i)\equiv1\bmod r\). This follows from the extra factor in \(D_0=B\operatorname{rad}(B)\), even at r=2. Dividing further by \(\ell_i^{e_i}\) preserves the unit. At \(r=\ell_j\) the exact exponent condition makes \(L_j(t)\) a unit; for \(i\ne j\) the difference \(a_i-a_j\) is nonzero modulo r and their fixed denominator is invertible mod r. The input p(t) is a unit there too. Every other prime exceeds \(s+1\) and, since the slopes are units, the \(s+1\) forms cannot cover all residues by their roots. This proves admissibility. Finally all \(L_i\equiv1\bmod a_i\) since p has the seed phase, \(K_i\) is invertible mod \(a_i\), and \(\ell_i\equiv1\bmod a_i\).

At simultaneous prime outputs, the new first denominator is \(K_i\ell_i^{e_i}L_i\). The prime \(L_i\) is distinct from the frozen factors, from \(p\), and from the auxiliary prime for all sufficiently large t. Both new primes have residue 1 mod \(a_i\). The signed exponent coordinates associated with them multiply **every** fiber by \(3(2e_i+1)\). The same count formula \(\tfrac12F(-1)+F(-p)\) holds with the composite unit group: positive factors of \((pK)^2\) give the two other denominators, one congruence implies the other, and the antisymmetric swap has no fixed point at target −1 for an odd modulus. The input p has the unchanged seed target. Thus the two count contributions are each multiplied by exactly the same prescribed odd factor.

## The billion-range witness becomes a conditional count family

Use the 21 residuals \(3,7,\ldots,83\) from the [billion-range census](https://github.com/eliottcassidy2000/math/commit/e7960718f3985a04ec8f97a9f38d7e177e824c63). Both seed primes 287,567,281 and 651,412,441 have twenty zero counts followed by respectively **5 and 2** decompositions at residual 83. Hence, conditional on Dickson, infinitely many hard-progression primes have least residual 83 and exactly \(15(2e+1)\) decompositions at that residual, for each prescribed e; there is another family with exactly \(6(2e+1)\). The least-residual statement follows because every smallest denominator exceeds p/4, and at any successful fixed residual \(a<p\) the other denominators exceed K (their reciprocal sum is \(a/(pK)<1/K\)). Quantitative Hardy–Littlewood gives a separate positive lower bound \(\gg_{e} X/(\log X)^{22}\) for each fixed family. This is conditional and places no restriction on successes outside the specified rows.

### Exact replay of the two seed count vectors

~~~js
function fac(n) {
 const A=[];for(let l=2;l*l<=n;l++)if(n%l===0){
  let e=0;while(n%l===0){e++;n/=l;}A.push([l,e]);
 }
 if(n>1)A.push([n,1]);return A;
}
function count(p,a) {
 let F=Array(a).fill(0);F[1]=1;
 for(const [l,e] of fac((p+a)/4)){
  const Q=Array(a).fill(0), powers=[1];
  for(let j=1;j<=2*e;j++)powers.push(powers.at(-1)*l%a);
  const inv=Array.from({length:a},(_,j)=>j).find(j=>j*powers[e]%a===1);
  for(const u of powers)for(let v=1;v<a;v++)Q[((u*inv%a)*v)%a]+=F[v];
  F=Q;
 }
 return F[a-1]/2+F[(a-p%a)%a];
}
for(const [p,c] of [[287567281,5],[651412441,2]]){
 for(let a=3;a<=83;a+=4)if(count(p,a)!==(a===83?c:0))throw Error([p,a]);
}
~~~
