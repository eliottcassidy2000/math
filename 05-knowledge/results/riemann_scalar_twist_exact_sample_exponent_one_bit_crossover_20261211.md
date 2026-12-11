# What a scalar-twist observer loses by keeping only one bit

The [all-pair transport and first-marker observer](https://github.com/eliottcassidy2000/math/commit/761420e7470ee795f28c5fd52ec2223488615731) provide the input laws and a full-observation bound within a factor of two. Here the full-observation upper bound has the **sharp prefactor 1** at fixed depth in the large-sample limit. The single bit “is it a doubled power?” preserves the exponent at p=7 but not in general at p=3 or p=5; the valuation alone is worse, since it has exact aliases. The nearby modular Rényi crossover suggests asking which statistical order detects the loss, but the two experiments are different.

## Experiment

Let p be an odd prime, B≥1, 0≤t≤B, a=1−1/p, and L=ceil((B−t)/2). Multiply the observed normalized fiber size by p^B. The resulting integer X has linear atoms p^j (0≤j<t) and marked atoms 2p^j (t≤j<t+L), each of mass a p^(−j) in its specified range; the remaining mass p^(−t−L) sits at p^(B−L). All samples are independent. Decoder risk is the maximum over stages of the probability of an incorrect stage; randomization is allowed. We study this exact size-biased chart law, not the cost of measuring a fiber from orbit points.

Write r=(p−1)p^(−B) and λ=1−r. The first-marker decoder of the preceding note has worst-case error exactly λ^n for n independent reads.

## 1. Full reads: sharp asymptotic minimax prefactor

At fixed p,B the full-read minimax error is λ^n(1−o(1)). To see why the factor 1/2 from a common submeasure is not sharp, restrict to stages B−1 and B. Let Z=p^(B−1). The common single-read support is the linear prefix and Z. Stage B−1 gives this support total mass λ and gives Z mass p^(−B). The likelihood ratio of stage B relative to stage B−1 is 1 on the prefix and p−1 at Z. This remains true at B=1, when the prefix is empty.

Conditional on a completely shared sample at stage B−1, the count K of Z has distribution Bin(n,p^(−B)/λ). Put α=p^(−B)/(2λ). For any decoder of worst-case error e, its mass of correct decisions at B−1 on shared samples with K≥αn is at most (p−1)^(−αn)e, by changing measure to stage B. Therefore
```
e ≥ λ^n Pr[Bin(n,2α) ≥ αn] − (p−1)^(−αn)e.
```
The binomial probability tends to one, even with an exponentially small deficit at fixed p,B. Together with the first-marker upper bound this proves the claim. This limit is not asserted uniform in B; the count of the zero-square atom in the shared samples is what gives the improved lower bound.

## 2. One bit: the exact exponent and its prime crossover

Keep only M=1 when X is doubled, and M=0 otherwise. Its Bernoulli success probability is q_t=p^(−t)(1−p^(−L)). Thus q_B=0, q_(B−1)=r, and if B≥2, q_(B−2)=pr. Also q_t≥p q_(t+1). For B=1 the bit has optimal error exponent −log(1−r). For B≥2 the exact minimax exponent (negative log error divided by n in the limit) is
```
min{ −log(1−r), C(r,pr) },
C(r,pr) = D(x || r),
x = log((1−r)/(1−pr)) / log(p(1−r)/(1−pr)),
D(x || r) = x log(x/r) + (1−x) log((1−x)/(1−r)).
```
For clarity, the binary Bernoulli likelihood threshold between r and pr is x. The two binomial tails there have exponent D(x||r)=D(x||pr), by bounding a tail above by its largest mass times n+1 and below by the mass nearest the threshold. Equal-prior and minimax risks differ by at most a factor of two for a binary problem. Between 0 and q>0 the shared all-zero sample gives exponent −log(1−q).

Why need we check only the last two positive probabilities? For any q_t>q_u≥r, apply a randomized map to each bit, taking Bernoulli parameter q to A+Sq where S=(p−1)r/(q_t−q_u), A=r−S q_u. Then 0≤S≤1, A≥0 and A+S≤1, since q_t≥p q_u and S≤r/q_u. The resulting pair has probabilities pr and r. This proves that the terminal positive pair is hardest among the positive pairs. The endpoint pair (r,0) is hardest among pairs involving zero. Finally the full multi-stage maximum-likelihood decision has error at each stage bounded by the sum of its binary likelihood-comparison errors (counting ties in both directions), giving the lower bound on the multi-stage exponent; restriction to either hard pair gives the upper bound.

The criterion for preserving the full-read exponent is exact:
- p≥7: it is preserved at every B. The Hellinger affinity for the positive terminal pair is at most 1−r(√p−1)^2/2 < 1−r, by the arithmetic/geometric mean inequality applied to the two failure probabilities. The binary likelihood-comparison tail has exponent at least minus log affinity (Markov on the square root of the likelihood ratio).
- p=5: it is preserved at B=1,2 only. At B=2 the affinity is (√80+√105)/25 < 21/25. At B=3 the threshold is below 1/12 because 5·105^11>121^11, and D(1/12||4/125)<−log(121/125) because 121·11^11<48·12^11. Thus the positive pair is strictly harder at B=3.
- p=3: it is preserved at B=1 only. At B=2 the threshold is below 1/2 because (2/9)(7/9)<(2/3)(1/3); D(1/2||2/9)<−log(7/9) follows from (7/4)(1/2)<1.

The strict losses extend to all smaller r in those two primes. To see it, write r=η r₀, and generate a smaller pair by independently replacing each Bernoulli output by zero with probability 1−η. For each Chernoff affinity Σ_i P_i^(1−s)Q_i^s, weighted geometric mean is concave and homogeneous, so the affinity of the thinned pair is at least 1−η plus η times that of the original pair. Minimizing over s retains this inequality. The minimum affinity is exp(−C): differentiating in s makes the normalized geometric-mean tilted law have equal expected log likelihoods, hence Bernoulli parameter x and divergence C. Consequently exp(−C(r,pr)) ≥ 1−η+η exp(−C(r₀,pr₀)) > 1−r.

## 3. Valuation alone: the exact aliases

Let h=B−L and let G be geometric on the nonnegative integers with Pr(G≥j)=p^(−j). The p-adic valuation of X has exactly the law of min(G,h). If B−t is even, the zero atom is the only atom of valuation h, with weight p^(−h). If B−t is odd, the final doubled atom also has valuation h, giving combined weight a p^(−h)+p^(−h−1)=p^(−h). This is why taking the valuation destroys the distinction between stages B−2L and B−2L+1 whenever both exist. For B≥2 the minimax error from valuation alone never drops below 1/2, even though distinct caps can be learned from the maximum valuation. In contrast the mark alone is consistent, but can lose the error exponent. The unit mark and the valuation are not interchangeable, and none of these finite-chart results imply global Frobenius compatibility.

## Exact checks

The integer replay checks the coarsened histograms, the probability and separation of marked bits, the terminal likelihood ratio, and the rational tests at p=5. It reports 38,838 checks.

```js
function law(p,B,t){
 const f=new Map(),L=Math.ceil((B-t)/2),add=(k,v)=>f.set(k,(f.get(k)||0n)+v);
 for(let j=0;j<t;j++)add(p**BigInt(j),(p-1n)*p**BigInt(B-j-1));
 for(let j=t;j<t+L;j++)add(2n*p**BigInt(j),(p-1n)*p**BigInt(B-j-1));
 add(p**BigInt(B-L),p**BigInt(B-t-L));return f;
}
function replay(){
 let checks=0;
 for(const p of [3n,5n,7n,11n,13n,17n,19n])for(let B=1;B<=24;B++){
  let P=p**BigInt(B),r=p-1n,prev=null,marks=[];
  for(let t=0;t<=B;t++){
   const f=law(p,B,t),L=Math.ceil((B-t)/2),h=B-L,g=Array(B+1).fill(0n);let q=0n;
   for(let [x,w] of f){let j=0;while(x%p===0n){j++;x/=p;}g[j]+=w;if(x===2n)q+=w;else if(x!==1n)throw Error("atom");}
   for(let j=0;j<=B;j++){
    let w=j<h?(p-1n)*p**BigInt(B-j-1):j===h?p**BigInt(B-h):0n;
    if(g[j]!==w)throw Error("valuation");checks++;
   }
   if(q!==p**BigInt(B-t)-p**BigInt(B-t-L)||prev!==null&&prev<p*q)throw Error("bit");
   marks.push(q);prev=q;
  }
  if(marks[B-1]!==r||B>=2&&marks[B-2]!==p*r)throw Error("last marks");
  const f=law(p,B,B-1),g=law(p,B,B),z=p**BigInt(B-1);
  let mass=0n;for(const [x,w] of f)if(g.has(x)){
   if(g.get(x)!==w*(x===z?p-1n:1n))throw Error("likelihood");
   mass+=w;
  }
  if(mass!==P-r||f.get(z)!==1n)throw Error("tail mass");checks++;
 }
 if(!(5n*105n**11n>121n**11n&&121n*11n**11n<48n*12n**11n))throw Error("p5");
 return checks+2;
}
console.log(replay());
```
