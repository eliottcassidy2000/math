# A joint Gaussian law, and a maximum law, for fixed Erdős–Straus denominators

Fix distinct primes q_1,…,q_k all 3 mod 4 and put x_i=(p+q_i)/4. Sample p uniformly among primes p≡1 mod M in (X/2,X], where M is fixed and divisible by 4 (in particular M=840 or 4). Let C_i(p) count distinct unordered decompositions containing x_i, and L=log log X. Using the [signed-valuation count and tiling lemma](https://github.com/eliottcassidy2000/math/commit/d42384711e2dd14bcda82e727b81c14c54a397d5), we obtain:

1. The vector with coordinates
```
(log max(1,C_i(p)) − (log 3)L) / ((log 3) sqrt(L))
```
converges jointly to **independent standard normal** variables. At finite p the rows are not independent.
2. If C_bank counts the distinct triples supplied by at least one of these denominators, the same normalization of log max(1,C_bank) has limiting distribution function **Phi(t)^k**. This is a maximum law for the log of a sum, not a Gaussian law with k times the variance.

The bank is fixed in this statement. The Gaussian limit does not rule out any exceptional primes and does not decide [Erdős #242](https://www.erdosproblems.com/242).

## The local integer count differs from the shifted factor count by bounded noise

For an odd prime q_i, choose a primitive root g_i. For all but a relative density-zero set of p, x_i has at least h_i=(q_i−1)/2 **distinct** prime factors congruent to g_i modulo q_i. Use the truncated shifted-factor second moment in that fixed auxiliary class: mean (log log X)/(q_i−1)+O(1), variance O(log log X). This uses [Bombieri–Vinogradov](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/6385-11511_2006_Article_BF02399204.pdf#page=10) and Mertens in a fixed progression, as in the argument below. Exclude the finitely many primes dividing M, q_i, or any difference of distinct q values.

Take exponent 1 on each of these h_i coordinates as a signed core. Its image contains the full signed interval [−h_i,h_i] in a primitive-root chart, hence every unit. For a coordinate of actual exponent e≥1, the core occupies a length-three interval, and floor((2e+1)/3)≥(2e+1)/5. The other coordinates remain unrestricted. The disjoint-translate lower bound and the trivial signed-box upper bound therefore give, on this density-one event,
```
(3/2)·5^(−h_i)·tau(x_i²) ≤ C_i(p) ≤ (3/2)·tau(x_i²).
```
There is no assertion of uniformity in q_i here. For each fixed shift, Omega(x_i)−omega(x_i) is bounded in probability by the prime-power argument in the [one-row proof](https://github.com/eliottcassidy2000/math/commit/d42384711e2dd14bcda82e727b81c14c54a397d5): the argument only uses that the shift is fixed and that primes dividing it form a finite exceptional set. Thus log max(1,C_i(p)) = (log 3)omega(x_i) + O_P(1) simultaneously for the fixed bank.

## The common residue phase gives a categorical, not product, model

For a fixed moment of order h, count primes l≤X^(1/(4h)) in each x_i. Dropping larger prime factors changes every count by O(h). Exclude l dividing M or some q_i or difference q_i−q_j, and l≤k+1. At each remaining l, the requirements p≡−q_i (mod l) are distinct reduced classes. The matched model has **one categorical draw** at l, with probability 1/(l−1) for each of the k row labels and the remaining probability on no label. These draws are independent *across different* l. In the moment expansion, assignments of two different labels at one l vanish in both the prime and model counts; repeated occurrences of the same label collapse to a single one. Across different l the compatible conditions join to one class by CRT, with modulus at most M X^(1/4). The total prime-versus-model error is negligible after normalization by Bombieri–Vinogradov: each squarefree product has O_{h,k}(1) ordered factorizations and labelings, and the centering factors grow only polynomially in log log X. This is the [small-prime shifted-prime moment argument](https://dms.umontreal.ca/~andrew/PDF/ErdosKac.pdf#page=9) with a shared row label at each modulus.

For fixed real coefficients a_i, the model variance at l for the linear combination of row indicators is
```
sum_i a_i² /(l−1) − (sum_i a_i)² /(l−1)².
```
Its sum is L·sum_i a_i²+O(1); every off-diagonal contribution is bounded because sum_l (l−1)^−2 converges. Higher cumulants at each l are O_{h,a,k}(1/l), since the nonzero outcomes are bounded and rare. Equivalently, after centering, only pairings contribute at leading order to the normalized moments. Therefore each linear combination converges to the normal law with variance sum_i a_i², and the Cramér–Wold criterion gives the joint limit. This is where finite-phase dependence disappears at the square-root scale, not before.

## No triple belongs to two of the named rows

If p²>q_iq_j, then 1/x_i+1/x_j>4/p. This excludes any positive triple containing both distinct denominators. Thus for sufficiently large p, C_bank = sum_i C_i(p) exactly. Its log differs from the largest log-row count by at most log k on the density-one event on which all rows are nonempty. The maximum of the independent limiting normals has cdf Phi(t)^k.

For a finite check with the bank (3,7,11,23,47,59,83), the replay counts actual triples on each row and rejects any overlap. At p=18,779,881 the seven row counts are (18,0,2,146,2,1,0), giving 169 distinct triples.

```js
function checkBank(p,ports){
 const P=BigInt(p),all=new Set(),sizes=[];
 for(const q of ports){
  if(p<=q||(p+q)%4)throw Error("domain");
  const Q=BigInt(q),X=(P+Q)/4n,XX=X*X,vals=[1n];let t=X;
  for(let l=2n;l*l<=t;l++)if(t%l===0n){
    let e=0;while(t%l===0n){t/=l;e++;}const old=vals.slice();let z=1n;
    for(let k=1;k<=2*e;k++){z*=l;for(const d of old)vals.push(d*z);}
  }if(t>1n){const old=vals.slice();for(const d of old)vals.push(d*t,d*t*t);}
  const loc=new Set();
  for(const u of vals)for(const j of [0n,1n]){
   const a=P**j*u,b=P*P*XX/a;
   if((P*X+a)%Q||(P*X+b)%Q)continue;
   const y=(P*X+a)/Q,z=(P*X+b)/Q;
   if(4n*X*y*z!==P*(X*y+X*z+y*z))throw Error("identity");
   loc.add([X,y,z].sort((a,b)=>a<b?-1:a>b?1:0).join());
  }
  if([...loc].some(x=>all.has(x)))throw Error("overlap");
  for(const a of loc)all.add(a);sizes.push(loc.size);
 }
 return [sizes,all.size];
}
const bank=[3,7,11,23,47,59,83];
const out=[checkBank(2521,bank),checkBank(26041,bank),checkBank(18779881,bank)];
if(JSON.stringify(out)!=="[[[0,0,0,2,0,0,0],2],[[6,0,2,5,0,0,2],15],[[18,0,2,146,2,1,0],169]]")throw Error("replay");
console.log(out);
```
