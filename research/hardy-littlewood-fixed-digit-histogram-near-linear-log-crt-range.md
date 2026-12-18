# Exact digit histograms: the CRT logarithm can reach k/log k

The [marked digit-histogram CRT theorem](https://github.com/eliottcassidy2000/math/blob/fbf4449433855ead2fcb53d17de1c1c1c9e1bd66/research/hardy-littlewood-fixed-digit-histograms-marked-crt.md) charges every nontrivial character its worst-case bound. Counting the low-escape characters instead improves the relative-error range from exp(c√k) to
```
m ≤ exp(c_A k/log(k+2)),       relative error O_(b,δ,A)(k^(-A)).
```
This holds for every fixed A>0, with c_A>0 depending on A, b and δ, uniformly for a specified k-digit histogram containing at least δk zeros and δk ones, and for any fixed suffix of any length. It is an exact integer CRT count estimate, not an estimate on prime-weighted digits. See also [Mauduit and Sárközy](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/en/publishing-house/journals-and-series/acta-arithmetica/all/81/2/109590/on-the-arithmetic-structure-of-the-integers-whose-sum-of-digits-is-fixed) for the different conditioning on a sum of digits.

## Character contraction using all disjoint adjacent pairs

Write g=gcd(m,b−1) and n=m/g, with gcd(m,b)=1. The case n=1 is exact. The digits fix the residue modulo g, and it suffices to bound relative error from the uniform distribution on that coset.

Use the predetermined adjacent pairs with low positions 0,2,4,… inside the variable block. At a character h modulo m the exchange of 0 and 1 has a phase governed by the fractional part of b^r h(b−1)b^(2j)/m, where r is the suffix length and j indexes pairs. Passing to the reduced frequency t=b^r h(b−1)/g modulo n has g-to-one fibers and makes the sequence of fractions B^j t/n, with B=b². Call a pair active if the distance of this fraction to an integer is at least ε=1/(2(B+1)).

If T pairs are active, keep any J=min(T,floor(δk/4)) of them. Conditional on unordered contents of those pairs, swapping their orders gives independent fair choices for literally unequal contents. When a pair holds {0,1}, its absolute character average is at most cos(πε). On exposing any next pair, its probability of holding {0,1} is at least δ²/2, since at most δk/2 positions have already been exposed. Iterating conditional expectation bounds the absolute Fourier coefficient by exp(−cT), for all sufficiently large k, with fixed c=c(b,δ)>0: J≥(δ/4)T since there are at most k/2 pairs. No independent-digit assumption is used.

## Counting words and pooling frequencies

Put L=ceil(log_B n)+2. For 1≤t<n, let q(t) count active positions in the first L iterates under multiplication by B modulo 1. If all iterates in the block were quiet, their centered representatives would have to be exact successive multiples of B: any error would be an integer of magnitude at most (B+1)ε<1. Starting from absolute value ≥1/n would then exit the quiet interval before the end. Thus q(t)≥1.

The first L base-B digits of t/n specify an interval of length B^(−L)<1/n, hence at most one frequency. Quiet iterates have first digit either 0 or B−1; the choice cannot change through a consecutive quiet run, by the same centered multiplication test. With q active positions the number of possible words is therefore at most
```
binomial(L,q) B^q 2^(q+1).
```
Split the digit pairs into K=floor(floor(k/2)/L) full consecutive blocks. For K≥1 the active counts in them are q(B^(jL)t mod n), j=0,…,K−1. The maps t↦B^(jL)t are permutations of the nonzero reduced frequencies. Hölder with exponent K in each factor gives
```
Σ_(t≠0) exp(−c Σ_j q(B^(jL)t))
  ≤ Σ_(t≠0) exp(−cK q(t))
  ≤ 2[(1+2B exp(−cK))^L−1].
```
Fourier inversion, grouping the g identical bounds per reduced frequency and dividing by the coset main term g/m, gives this last expression as a uniform bound on relative error. Choosing c_A small enough in the asserted range gives K≥C_A log(k+2) and L=O(k), making the bound O(k^(-A)). Every residue outside the coset still has probability zero.

## What this does and does not buy for the prime problem

Use exactly the same named suffix and two marked prime powers as in the starting theorem. Their full joint modulus, including any other wheel primes, may now be as large as exp(c_A k/log(k+2)), with the same relative error for each allowed root. This is useful for evaluating local integer statistics after pinning the whole histogram, not just the digit sum.

At k comparable to log X the range still has log m=o(log X). Applying the [small-CRT actual-prime mass bound](https://github.com/eliottcassidy2000/math/blob/c9873eae392b0a9529e54487fe33eda1bf4661a1/research/hardy-littlewood-two-mark-small-crt-mass-bound.md) to H=exp(c log X/log log X) still gives at most O(X/(log² X (log log X)²)) after normalization. Thus the improvement does not make the short-modulus bank carry a positive proportion of the predicted twin main term. The power-sized product forecast, or an alternative signed pooling, is still needed.

The structural move is the same distinction as in the [archived marked shortest reads](https://github.com/eliottcassidy2000/abstract-structures/blob/bd7866d4451482764f60391f67479459557ae340/abstract-concepts/gilbreath-common-sign-end-gap-interval.md): compare how many addresses actually require the worst-case repair with the cost of charging it to everyone. Here the addresses are base-B words, not prime placements or sign intervals.

## Almost every modulus reaches power size

The logarithmic barrier is for **uniform control of every modulus**; [the resonant family](https://github.com/eliottcassidy2000/math/blob/13f619c772f75e22d21c4127271648546246b512/research/hardy-littlewood-histogram-crt-nearly-exponential-range-sharp.md) shows that distinction is necessary. If exceptional moduli can be discarded, there is a genuinely power-sized result.

**Theorem.** For fixed b and δ, there are c_0,c_1>0 such that, for Q≤exp(c_0 k), all but O(Q exp(−c_1√k)) moduli m≤Q coprime to b satisfy the coset formula with relative error O(exp(−c_1√k)). The exceptional set is independent of the typical histogram, the chosen residue, and the length and contents of the fixed suffix. In particular this applies to almost every ordered pair of distinct prime radices in a common dyadic interval of size exp(c_2 k), even with a fixed extra coprime wheel, for sufficiently small c_2>0.

**Proof.** Group the reduced character fractions t/n by their reduced denominators d. The nonzero fractions in that sum are exactly the reduced fractions h/d for d>1 dividing n, each once. So the sum over all m≤Q of the relative-error majorants is at most
```
Q Σ_(2≤d≤Q, gcd(d,b)=1) d^(-1) Σ_(1≤h<d, gcd(h,d)=1) exp(−c T(h/d)).
```
Here T counts active pairs as before, with the suffix rotation already absorbed into the permutation of frequencies. The outer factor uses only that d divides m, so has at most Q/d multiples.

For each dyadic shell R/2<d≤R, take L=ceil(2 log_B R)+2. Now count words **across denominators**. Distinct reduced fractions with denominators at most R have separation at least 1/R², and a length-L word describes an interval of length less than 1/R². Thus the same quiet-run coding bounds the number of fractions in the whole shell with q active positions by 2 binomial(L,q)(2B)^q. The q=0 case is still excluded. Multiplication by B^(jL) preserves the reduced denominator and permutes the shell, so Hölder bounds the unweighted frequency sum on that shell by
```
2[(1+2B exp(−c floor(floor(k/2)/L)))^L−1].
```
When R≤exp(√k) this is O(exp(−c'√k)), by absorbing the factor L. For exp(√k)<R≤2Q, choose c_0 sufficiently small that the expression is O(R^(1/2)): K is then at least a sufficiently large constant, so 2B L exp(−cK) ≤ (log R)/2. The shell weight 1/d≤2/R makes the large-shell sum O(exp(−√k/2)). The smaller shells are bounded by a convergent geometric sum of their weights times O(exp(−c'√k)). Hence the mean majorant over m≤Q is stretched-exponentially small. Markov at a smaller stretched-exponential threshold yields the stated count of exceptions. All bounds depend only on b,δ,k,m, so one exceptional set works for all the named data.

For the prime-pair corollary take radices in [U,2U] with U=exp(c_2 k), and use Q=4WU² for a fixed wheel W prime to b. Ignore the finitely many primes dividing W or b(b−1). Each modulus Wuv has at most two ordered presentations. There are order U²/(log U)² such pairs by the prime number theorem, whereas the number discarded is O(WU² exp(−c_1√k)). So the fraction discarded tends to zero, and each surviving modulus evaluates the complete **integer** wheel and both named radix roots with the relative error above. This proof does not cover all individual moduli, and the density-one statement on the integer carrier is still not a prime-weighted estimate. In particular it gives no account of concentration on the exceptional moduli or conversion to actual twin starts.

## The power-size triangle has the full predicted integer-carrier mass

Here the exceptional moduli can also be discarded in the **weighted total**, if the specified histogram is near uniform. Take k digits with each digit count differing from k/b by at most C√(k log k) for fixed C. Fix the carry suffix as before and let the expectation below be uniform on this one histogram. Fix an integer wheel W coprime to b(b−1), and let its twin-survival fraction be δ_W. Use first-depth marks at distinct primes u,v>exp(√k) with uv≤exp(γk), with γ>0 small enough for the almost-all theorem, also γ<log b. Exclude the finitely many primes dividing Wb(b−1). Then
```
Σ_(u,v) (log u)(log v)
  Pr[the W twin wheel passes, u|N+1, v|N+3]
    = δ_W (γ²/2) k² + O(k^(3/2)).
```
The near-uniform hypothesis is stronger than requiring two abundant digits; it is used here to bound the actual integer mass on bad moduli, not to define the good set.

Partition the pairs into dyadic radix boxes with side scales U,V. Each box has O(UV exp(−c√k)) ordered exceptional pairs by the almost-all theorem, since an admissible product modulus Wuv has at most two presentations. For the unconditioned k-digit block a specified root mod uv has probability at most 1/(uv)+b^(−k), regardless of the suffix. Stirling's formula gives the stated histogram unconditioned probability at least k^(−C') (expand the multinomial entropy about the uniform vector). Thus on the fixed histogram, even for the exceptional moduli, the probability of the two marks is at most k^(C')(1/(uv)+b^(−k)). The wheel can only reduce it. Since UV≤exp(γk), the exceptional total in each box, weighted by the log radices, is stretched-exponentially small after absorbing polynomial factors. There are O(k²) boxes. This proves that the actual integer-carrier mass on the discarded moduli is negligible, not only their hypothetical main terms.

On the remaining moduli apply the density-one relative error. The independent CRT main term for each pair is δ_W/(uv); each named mark individually avoids the twin-forbidden roots at its radix. Finally ∑_(p≤x) log p/p=log x+O(1) follows from the divisor identity for log(⌊x⌋!) and the elementary Chebyshev bound, after removing higher prime powers. Applying it twice gives the area of log u,log v>√k with log u+log v≤γk, namely (γk−2√k)²/2 with O(k) error; the equal-radix terms are negligible. This is the stated main term. **No prime indicator is present on N or N+2.** Inserting those indicators still requires the missing arithmetic argument.

### Shell audit

~~~js
function shells(b,R,K){
 const B=b*b,L=Math.ceil(2*Math.log(R)/Math.log(B))+2,eps=2*(B+1);
 const gcd=(a,b)=>b?gcd(b,a%b):a, rec=[],keys=new Set;
 for(let m=Math.floor(R/2)+1;m<=R;m++)if(gcd(m,b)===1)for(let j=1;j<m;j++)if(gcd(j,m)===1){
   let h=j,z=0,word="";
   for(let i=0;i<L;i++){z+=eps*Math.min(h,m-h)>=m;word+=Math.floor(B*h/m)+",";h=B*h%m;}
   if(z===0||keys.has(word))throw Error("Farey code");keys.add(word);rec.push([m,j,z]);
 }
 const M=new Map(rec.map(([m,j,z])=>[m+":"+j,z])),X=rec.reduce((s,[m,j])=>{
   let z=0;for(let w=0;w<K;w++){z+=M.get(m+":"+j);for(let l=0;l<L;l++)j=B*j%m;}return s+Math.exp(-z);
 },0),Y=rec.reduce((s,[m,j,z])=>s+Math.exp(-K*z),0);
 if(X>Y+1e-8)throw Error("Holder");return rec.length;
}
let n=0;
for(let b=2;b<=9;b++)for(const r of [11,31,65,137,250])
 for(const K of [1,2,4])n+=shells(b,r,K);
if(n!==338526)throw Error(n);
~~~

## Finite audit

The following checks the quiet-run word count and the pooled inequality on 118,797 nonzero frequencies in 991 small base/modulus cases. The finite floating-point check of Hölder is supplemental; the bound above is exact.

~~~js
function ledger(b,n){
 const B=b*b,L=Math.ceil(Math.log(n)/Math.log(B))+2, eps=2*(B+1), hist=Array(L+1).fill(0), words=new Set, counts=[];
 for(let j=1;j<n;j++){
  let r=j,t=0,last=-1,word="";
  for(let i=0;i<L;i++){
   const q=Math.floor(B*r/n),bad=eps*Math.min(r,n-r)>=n;
   if(!bad&&((q!==0&&q!==B-1)||(last>=0&&last!==q)))throw Error("quiet run");
   if(bad){t++;last=-1;}else last=q;
   word+=q+",";
   r=(B*r)%n;
  }
  if(!t||words.has(word))throw Error("word injection");
  words.add(word);hist[t]++;counts[j]=t;
 }
 let c=1;
 for(let j=1;j<=L;j++){c=c*(L-j+1)/j;if(hist[j]>2*c*(2*B)**j)throw Error("count");}
 for(const K of [1,2,4]){
  let test=0,cap=0;
  for(let j=1;j<n;j++){
   let z=j,v=0;
   for(let s=0;s<K;s++){v+=counts[z];for(let i=0;i<L;i++)z=(B*z)%n;}
   test+=Math.exp(-v);cap+=Math.exp(-K*counts[j]);
  }
  if(test>cap+1e-9)throw Error("Holder");
 }
 return n-1;
}
let cases=0,n=0;
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let b=2;b<=8;b++)for(let m=2;m<=240;m++)if(gcd(b,m)===1){n+=ledger(b,m);cases++;}
if(cases!==991||n!==118797)throw Error([cases,n]);
~~~
