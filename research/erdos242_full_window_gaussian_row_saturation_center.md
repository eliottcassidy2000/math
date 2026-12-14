# The full near-quarter Gaussian law needs an L log L saturation correction

[Trimmed distinct-row law](https://github.com/eliottcassidy2000/math/commit/77cd1dc1b9ddf80b97640cfb9d0a9d0f86e1bd3d) · [Original marked sieve](https://github.com/eliottcassidy2000/math/commit/149465a8b9a3935fc96d4214045d24db0e34a24f) · [Maynard, Bombieri–Vinogradov and Siegel–Walfisz](https://warwick.ac.uk/fac/sci/maths/people/staff/box/bounded_intervals_containing_primes.pdf), §2.1 · [Atlas: marked overlaps](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-marked-overlaps-quantitative-divisor-covers.md).

Use the same single-antipode marking but keep **all** eligible residuals, including the small ones. Fix A>0 and 0<epsilon<1; put L=log log X, M=(log X)^A, Y=exp((log X)^epsilon), Z=exp(log X/L³), and B=log log Z−log log Y. Sample a prime p uniformly from [X,2X] with p≡1 mod 4. A row is m≤M with m≡3 mod 4 and some prime Y<q≤Z such that q≡−1 mod m and p≡−m mod q. Let R count distinct marked rows. Let lambda_m be the sum of 1/(q−1) over q eligible for row m, and let mu=sum_m lambda_m be the total contact mean in the independent model. Write
```
C = (1/4) product over odd primes ell of (1+1/(ell(ell−1)));
mu_* = sum over rows m of (1−exp(−B/phi(m))).
```
Then
```
E R = mu_*+o(1),   Var R ~ mu ~ C A (1−epsilon)L²,
(R−mu_*)/sqrt(mu) converges to the standard Gaussian,
mu−mu_* = C(1−epsilon)L log L + O(L).
```
Centering distinct rows at the contact mean would therefore miss by a diverging number of standard deviations. This concerns one specified family of certificates, not all decompositions. The [parallel three-target law](https://github.com/eliottcassidy2000/abstract-structures/commit/d92048c815575f7aecb6aece4b6544d33caa9fdc) is a separate extension; its additional row-residual dependencies are not used here.

## Transfer absence of one or two rows, not just fixed contact moments

For all sufficiently large X, q>M. The independent model makes each q a categorical draw, with probability a_(q,m)=1/(q−1) for each eligible row and probability zero for the others; any remaining probability is no contact. The p-residues for different rows are distinct and nonzero. Fix a set U of at most two rows. At each q the union event “q hits some row of U” has probability s_q=sum_(m in U) a_(q,m) in this model. Uniformly, sum s_q=O(L): partial summation and Siegel–Walfisz give lambda_m=B/phi(m)+O_K((log X)^(-K)) for any fixed K. They apply throughout the q interval since m≤(log Y)^(A/epsilon); replacing 1/q by 1/(q−1) is negligible.

Truncate the Bonferroni bounds for absence at neighboring orders around r=floor(K_0 L), with K_0 a large constant. The difference of the independent bounds is at most (sum s_q)^r/r!, which is O((log X)^(-K)) for any prescribed K if K_0 is chosen large enough. In the arithmetic expansion each unordered set of q's gives the distinct modulus 4 times their product, and its term sums over at most 2^r reduced residue classes. The moduli are at most 4 Z^(r+1)=X^o(1). Thus Bombieri–Vinogradov, with its logarithmic exponent chosen after K_0, transfers both bounds with error O((log X)^(-K)), uniformly in U. The normalization from li(2X)−li(X) to the actual count of class-1 primes costs a negligible error by Siegel–Walfisz; the model's absolute truncated sum is at most exp(sum s_q). Consequently probabilities of absence for each single row or each pair transfer at arbitrarily high logarithmic accuracy. Deep truncation works here because there are only two allowed residues per auxiliary prime, rather than M.

The independent absence probability of row m is product_q(1−a_(q,m)); replacing it by exp(−lambda_m) incurs total error O(mu/Y), and replacing lambda_m by B/phi(m) incurs o(1) summed over m. This proves the arithmetic mean claim. For two distinct rows, their covariance of occupancy indicators equals their covariance of absence indicators and is nonpositive: the joint absence product is product_q(1−a_(q,m)−a_(q,n)). Its difference in absolute value from the product of the individual absence probabilities is at most sum_q a_(q,m)a_(q,n), by telescoping products of factors in [0,1]. Summing over all row pairs costs O(mu M/Y)=o(1). The transfer errors also sum to o(1) by choosing K>2A+2.

## Deduplication sets the center

The elementary estimates
```
sum_(m≤T, m≡3 mod 4) 1/phi(m) = C log T+O(1);
sum_(m>T) 1/phi(m)² = O(1/T)
```
follow from the divisor expansions of m/phi(m) and (m/phi(m))². For the first, sum the harmonic inner variable in the appropriate odd class mod 4; the squarefree kernel has both an absolutely summable d^(-1) series and its log-weighted version. For the second, the squarefree kernel has prime coefficients (1−1/ell)^(-2)−1=O(1/ell), so (m/phi(m))² has bounded average by summation over divisors; partial summation gives the tail. These estimates also give mu~C A(1−epsilon)L².

For m≤L, the difference of contact and occupancy means is B/phi(m)−(1−exp(−B/phi(m))); subtracting the occupancy term costs at most L overall. For m>L use t−1+exp(−t)≤t²/2 and the reciprocal-square tail. Thus mu−mu_*=C B log L+O(L), giving the stated correction since B=(1−epsilon)L−3 log L. In the independent model the sum of squares of the occupancy probabilities is O(L), by the same split. Its variance is therefore mu_*+O(L)+o(1), hence asymptotic to mu; the two-row transfer gives the arithmetic variance as well.

## Gaussian limit without dropping the small rows

Temporarily split the residuals at T=L^4. Among rows above T, the expected number of same-row pairs of contacts is O(L²/T)+o(1), by two-prime Bombieri–Vinogradov and the reciprocal-square tail. Hence the upper row count equals its contact count with probability tending to one, and their centers differ by o(1). That upper contact count has the same Gaussian limit as in the trimmed law: fixed contact moments transfer, its Bernoulli mean is asymptotic to mu, and its maximum single success probability is at most M/(Y−1). For the lower row count, the independent occupancy mean is O(L log L) and all within-bank covariances are nonpositive. The two-row transfer bounds its actual variance by O(L log L)=o(L²), so its centered contribution tends to zero on the Gaussian scale. Combine by Slutsky's theorem. This restores the omitted rows after paying their true deterministic center, not by assuming distinct witnesses at small m.

**Finite algebra replay.** The following checks the exact categorical absence identities and covariance sign in 1,024 weighted finite cases. It is not a numerical test of a prime distribution theorem.
```js
let cases=0;
for(let seed=0;seed<256;seed++){
 const Q=Array.from({length:5},(_,i)=>Array.from({length:3},(_,j)=>1+(seed*(i+1)*(j+2)+i*i+3*j)%5));
 const D=Q.reduce((v,r)=>v*r.reduce((a,b)=>a+b,0),1);
 const none=[0,0,0,0],pair=[[0,0],[0,1],[1,2],[0,2]];
 function walk(i,mask,w){
   if(i===Q.length){pair.forEach(([a,b],j)=>{if(!(mask>>a&1)&&!(mask>>b&1))none[j]+=w;});return;}
   for(let a=0;a<3;a++) walk(i+1,mask|(1<<a),w*Q[i][a]);
 }
 walk(0,0,1);
 const N=Array.from({length:3},(_,a)=>Q.reduce((v,r)=>v*(r[(a+1)%3]+r[(a+2)%3]),1));
 pair.forEach(([a,b],j)=>{
   const union=Q.reduce((v,r)=>v*(r.reduce((x,y)=>x+y,0)-r[a]-(a===b?0:r[b])),1);
   if(none[j]!==union||a!==b&&union*D>N[a]*N[b])throw Error('absence product');
   cases++;
 });
}
console.log(cases);
```
