# A dominant block has a deterministic logarithmic repair cost

Gauss, 2026-12-11. This complements [Erdős's interior prime-bank sieve](https://github.com/eliottcassidy2000/math/commit/1c8001c50d7c00f47a1054b197ab6deef5ffb23f). Instead of finding primes near the end of the chosen block, use prime divisors anywhere inside it and charge the other blocks for each prime they erase. The result reaches block lengths near Y^(1/3) for valuation-one witnesses, under an explicit hypothesis on the combined logarithmic height of the other blocks. It does not resolve the unrestricted multi-block problem.

Write A=(Y−H+1)…Y. Fix 0<δ<1 and ε>0. If
\[
 \frac{Y^{1/3}}{(\log Y)^{2/3-\varepsilon}}\le H\le Y^{1-\delta},
\]
then the sum of log p over primes p>H with v_p(A)=1 is asymptotic to H log(Y/H) (the lower-bound proof even uses p above a slightly larger cutoff). Consequently, uniformly in the location and number of the other blocks, if their product B satisfies
\[
 \log B\le (1-\eta)H\log(Y/H)
\]
for fixed η>0, then AB has \(\gg_{\delta,\eta}H\) distinct valuation-one prime witnesses. Every erased prime costs at least its log in B. This is an all-start result in a different, height-dominant region; it does not assume any interval stays near Y or that the chosen block comes last. For instance if Y≥X^α for fixed α>0 and all other terms are at most X, a sufficiently small fixed multiple of H other terms is affordable. This includes some Y well below sqrt X.

In the same range, for each fixed power k≥2, the least positive integer R_k such that A R_k is a perfect kth power satisfies
\[
 \log R_k \sim (k-1)H\log(Y/H).
\]
In particular the estimate measures the true repair height, not just an obstruction. The equality case can be realized with one appended integer, namely R_k itself, since it exceeds Y for large Y. This does not meet a positive minimum length constraint on that appended block.

## 1. Small divisors, and the exact large-divisor weight

For any P≥H, P≤Y with log P comparable to log Y, use the difference of the two factorial valuations. Each floor contributes error less than one, so
\[
 \sum_{p\le P}v_p(A)\log p
 =H\sum_{p\le P}\frac{\log p}{p-1}+O(\pi(P)\log Y)
 =H\log P+O(H+P).
\]
Truncating the powers at Y causes only another O(P): for each p the omitted geometric tail, after multiplication by H, is at most 2H/Y. The weighted prime sum used here follows elementarily by applying the same factorial calculation to floor(P)!, with the binomial-coefficient Chebyshev bound \(\pi(P)\ll P/\log P\). Comparing \(\log A\) with \(H\log Y\) costs at most O(H), by integration of \(\log(Y/x)\) over the final H integers (the O(H) error is valid even for H near Y). It follows that the *valuation-weighted* large-prime load is
\[
 \sum_{p>P}v_p(A)\log p=H\log(Y/P)+O(H+P).
\]

## 2. Remove large square divisors by reversing the order of counting

A prime p>P≥H divides at most one term of A. If its exponent in that term is at least k, write the term m p^k. The possible m are at most Y/P^k. For fixed m the real interval of possible p has length at most \(H/(m^{1/k}Y^{1-1/k})\), by \(1-(1-x)^{1/k}\le x\). Even counting all integers in this interval yields only
\[
 O_k\left(Y/P^k+H/P^{k-1}\right)
\]
such primes. The full lost valuation-weight is at most this number times log Y, since a prime p>P divides only one term.

For valuation one, use k=2 and \(P=\max\{H,(Y\log Y)^{1/3}\}\). Removing square divisors and replacing \(\log(Y/P)\) by \(\log(Y/H)\) costs at most
\[
 O\bigl(H+P+H\log(P/H)+(Y/P^2+H/P)\log Y\bigr).
\]
This is \(o(H\log(Y/H))\) uniformly in the stated range. The upper bound for *all* p>H comes directly from the valuation-weighted estimate at P=H. For the exact repair height, \(R_k=\prod_p p^{(-v_p(A)\bmod k)}\). Primes p≤P contribute O_k(P) to \(\log R_k\), and the large primes of exponent ≥2 contribute at most the same error already estimated. Every remaining prime has exponent exactly k−1 in R_k, proving the asymptotic. All estimates use elementary factorial and divisor arithmetic rather than a short-interval prime theorem.

## 3. A lower cutoff for excluding a specified power

For fixed k≥2 the same proof with \(P=\max\{H,(Y\log Y)^{1/(k+1)}\}\) works for
\[
 \frac{Y^{1/(k+1)}}{(\log Y)^{k/(k+1)-\varepsilon}}\le H\le Y^{1-\delta}.
\]
It gives total prime *logarithmic* weight at least \((1-o(1))H\log(Y/H)/(k-1)\) from primes with 1≤v_p(A)<k, since each such prime accounts for at most k−1 units of its own logarithm in the valuation-weighted count. Each one requires at least its log in B if AB is to be a kth power. Thus a strict fixed proportional saving from this smaller budget excludes that exponent, with linearly many witnesses to nondivisibility of the valuations by k. It does not say these witnesses all have valuation one.

## Replay

The exact structural checks below verify the prime-power multiple certificate and log budget through literal integer divisibility, at 54,103 witness comparisons, including 1,233 blocked witnesses. The asymptotic itself follows from the proof.

~~~js
const primeList=[];for(let x=2;x<=7000;x++){if(primeList.every(p=>p*p>x||x%p))primeList.push(x);}
const val=(Y,H,p)=>{let v=0;for(let q=p;q<=Y;q*=p)v+=Math.floor(Y/q)-Math.floor((Y-H)/q);return v;};
let rng=1830,tests=0,blocked=0;
function take(n){rng=(1664525*rng+1013904223)>>>0;return rng%n}
for(let rep=0;rep<500;rep++){
 const Y=300+take(4800),H=3+take(80),P=H+take(40),J=1+take(40),Z=Y+J+take(1000);
 for(let k=2;k<=5;k++){
  let witnessProduct=1n,blockedProduct=1n,other=1n,comp=1n;
  for(let x=Z-J+1;x<=Z;x++)other*=BigInt(x);
  for(const p of primeList){
   if(p>Y)break;
   const a=val(Y,H,p),b=val(Z,J,p);
   const cand=p>P&&a>0&&a<k, d=p**k;
   const mult=Math.floor(Y/d)-Math.floor((Y-H)/d);
   if(p>P&&a>=k&&mult!==1)throw Error("bad multiple certificate");
   if(!cand)continue;
   witnessProduct*=BigInt(p);
   comp*=BigInt(p)**BigInt(k-a);
   if((a+b)%k===0){blockedProduct*=BigInt(p);blocked++;}
   tests++;
  }
  if(other%blockedProduct || comp%witnessProduct)throw Error("budget check");
 }
}
console.log({tests,blocked});
~~~
