# Exact excursion checkpoint wheel, unique aligned ratios, and square-root CRT height law

Extends [Euler's two-loop zero-curvature classification](https://github.com/eliottcassidy2000/math/blob/b02a6d215335149878b4d9db0cdad81257fc9e6d/research/euler-gilbreath-three-shore-zero-curvature-language.md), the [actual 64 three-shore prime bank](https://github.com/eliottcassidy2000/math/blob/f2e18d2a465de448b3fe4c7c8e15cf78158438c5/research/gilbreath-all64-genuine-three-shore-actual-prime-binary-depth-three.md), and our marked integral height question. A return to pair 11 stores a binary excursion, but both vertices of the pair, not just one checkpoint, impose a strictly stronger primorial bound. At an unramified prime the *only* two optimal common alignments are a pair of opposite ratios. Their simultaneous integral lift has a sharp square-root height scale up to a small factor.

## 1. Full paired checkpoint wheel

Take r complete excursions, raw length 4r+2. At indices 4k,4k+1 (0≤k≤r) the raw symbol is1; at 4k+2,4k+3 (0≤k<r) it is 1+ε_k, ε_k∈{−1,+1}. Prime sites are p_0+2(Mi+c(b_i−1)), M>2c>0.

At odd prime p not dividing M, normalize by 2M. Put t=c/M mod p and
```
A={4k,4k+1: 0≤k≤r},  B={4k+2,4k+3: 0≤k<r}.
```
The common required-site union of *all* excursion words is A∪(B+t)∪(B−t). Every word includes A. Let s=4^−1 mod p, 1≤s<p, ℓ=r+1. Under scaling by s the mandatory checkpoint A becomes I∪(I+s) for the consecutive cyclic interval I=[0,ℓ−1]. If ℓ≤p, its size is
```
|A|=2ℓ−max(0,ℓ−s)−max(0,ℓ−(p−s)).
```
For larger ℓ it is all residues. Consequently every p with ℓ≥max(s,p−s) must divide M, for prime sites above p. Explicitly:
* p=4m+1: forced iff r≥3m;
* p=4m+3: forced iff r≥3m+1.

This improves Euler's one-checkpoint bound from r+1 to the exact paired-checkpoint cutoff, approximately 4r/3. Already one full loop forces 3|M. If both choices occur, then 3|c also: at p=3, with M divisible, the three shore classes must not exhaust F3.

## 2. Exact sufficiency and uniqueness of optimal common alignment

For any remaining prime p∤M, **t=2 or −2 makes the entire excursion union equal A**. Indeed B−2 and B+2 are precisely the first r and last r checkpoint pairs. Thus every excursion word (and even the joint union of its candidate sites) is admissible at that prime, using the same safe-root residues. This proves the paired-checkpoint cutoff is the exact universal forced-prime condition, not just a necessary lower bound.

Moreover if A is proper, p≥5 and r≥1, **these are the only ratios attaining the minimum local union size |A|**. Proof: use the scaled coordinates s above. Write J=[0,ℓ−2], C=(I∪(I+s))^c, C'=(J∪(J+s))^c. Since sB=J+2s and J+3s, requiring both translates of B in A is equivalently
```
C+u ⊆ C',  C−1−u ⊆ C',   u=s t−2s,
```
because 4s=1 mod p. The gaps C are one or two cyclic intervals of lengths max(0,s−ℓ), max(0,p−s−ℓ). The corresponding C' gaps are each extended **one place left** (including a single new point if the corresponding old gap is empty at equality). The two possible gap lengths differ by |p−2s|≥3 for p≥5. The larger nonempty interval of C therefore cannot be translated into the other, shorter gap of C'; it must fit into its own one-place extension. The only shifts that do that are u=0 and u=−1. Both satisfy the second inclusion too. Translating back gives t=±2. This is the exact common-phase alignment at every nonforced prime.

At p|M the required-site union of both loop orientations has size1 if p|c, otherwise3 (for odd p). Hence the local minimum there is1, attained by p|c. In particular at p=3 the latter condition is necessary for admissibility when both orientations are involved.

## 3. One marked integral lift with all local optimal ratios

Fix a finite tested prime bank (take every odd p≤B0), containing3. Let P be the product of forced primes by Section1, and Q be the product of the other tested odd primes. Require the marked integration convention: at forced primes both M,c vanish; at each other prime M is a unit and the common union attains the minimum |A| of the unramified chart. Then write M=P m, c=P C with m>2C>0. The uniqueness theorem implies
```
Q | (2m−C)(2m+C).
```
In particular every such simultaneous integral frame satisfies M>P sqrt(Q)/2. The lower bound is independent of local choices of sign. This is an explicit height cost of the coherent optimum, unlike multiplying local readouts without a common lift.

Conversely split the distinct prime factors of Q into U,V with U≤V and ratio V/U≤p_max, the largest prime of Q (assign each prime to the currently smaller product, then sort). Choose positive multipliers a,b with prime factors only 2 and3 such that
```
1 < Vb/(Ua) < 5/3.
```
There is always a choice with b=1 or3: put R=V/(U·2^k) in [1,2); if 1<R<5/3 take a=2^k,b=1; if R≥5/3 take a=2^(k+2),b=3 (ratio 3R/4); if R=1 take a=2^(k+1),b=3. Since Q omits 2 and3, a,b are coprime to Q. Set
```
m=Ua+Vb,  C=2(Vb−Ua).
```
Then m>2C>0 and 2m−C=4Ua, 2m+C=4Vb. For any p∈U or V exactly one of these factors vanishes; thus p∤m and the marked unramified condition is preserved. The height satisfies
```
P sqrt(Q)/2 < M < 6 P sqrt(Q p_max).
```
The construction works for every excursion length, every loop choice simultaneously, and uses one actual M,c across all primes. The local product minimum is therefore reachable at a square-root, not full-product, scale up to the largest-prime factor. If Q is empty choose any m>2C≥2.

If the bank extends to B0≥6r+2, the entire union of potential sites is admissible at every prime: there are at most 6r+2 distinct forms, so larger primes cannot cover all residues. This concerns the joint *admissible union*. Different excursion words require separate composite guards for actual adjacency; common admissibility does not force simultaneous consecutive-prime realization at one root. The prior guarded CRT mechanism plus Dickson would realize each chosen word; neither an unconditional infinitude nor a Gilbreath wall bound follows.

## 4. Replay the forced and unique alignment classifications

```js
for(let p=5;p<=101;p+=2){
 if(Array.from({length:p-2},(_,i)=>i+2).some(d=>d<p&&p%d===0))continue;
 let s=1;while(4*s%p!==1)s++;
 for(let r=1;r<p;r++){
  let A=new Set(),B=new Set();
  for(let k=0;k<=r;k++){A.add(4*k%p);A.add((4*k+1)%p);if(k<r){B.add((4*k+2)%p);B.add((4*k+3)%p)}}
  let l=r+1,num=2*l-Math.max(0,l-s)-Math.max(0,l-(p-s));
  if(num!==A.size||((A.size===p)!==(l>=Math.max(s,p-s))))throw Error("cutoff");
  if(A.size<p){
   let T=[];for(let t=0;t<p;t++)if([...B].every(b=>A.has((b+t)%p)&&A.has((b-t+p)%p)))T.push(t);
   if(T.join()!==[2,p-2].join())throw Error("alignment");
  }
 }
}
```

Historical dictionary: paired checkpoint intervals are Ferrers shoulders and improve the raw primorial cutoff; the two ratios ±2 are the signed wedge gluing directions, akin to the 1/8 modular multiplication wall; and the factorization (2m−C)(2m+C) is the Pythagorean/Fermat abstract difference-of-squares underlying the marked integral comparison height. This supplies an explicit comparison object carrying the exact local optimum plus its global lift bound, not an absolute shtuka or a proof of Gilbreath.
