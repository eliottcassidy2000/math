# Relative clock phase: the odd part costs at most four, the rational 2-part can cost six

2026-12-11. The four-point result for binary necklaces has a sharp extension to rational alphabets. Observe known words f and g of least periods P,Q through averages over a common time t of products of shifted symbols from the two words; the unknown relative displacement s is measured modulo d=gcd(P,Q). An order-k read means k symbol factors (repeated lags are permitted). We ask for families of mixed correlations that identify the relative displacement; pure autocorrelations are unaffected by it.

**Result.** For any rational words the odd primary part of the relative displacement is recoverable at order four. For the 2-part, both binary words still need at most four, one binary and one rational at most five, and two rational words at most six. These latter two bounds are sharp even when the rational alphabet is only {-1,0,1}. Order four can be necessary with an odd shared phase group. An unequal exponent on its own never raises the bound for the top-prime-layer route on that side: every lower pure frequency already lies in degree two, even for a rational word.

## Pure frequencies of one word

In CRT coordinates for P=p^e M write Fourier indices as (i,θ) with i mod p^e and θ mod M. Let S be the support of the exact Fourier transform. The supports appearing in the span of all k-lag products form kS, the k-fold sumset. In fact the coefficient at a fixed target character, as a function of the independent lags, has multivariate Fourier coefficients equal to the products of the original Fourier coefficients over tuples summing to that target. A single nonzero tuple implies that some lag choice has nonzero coefficient. Because the word is rational, S is Galois invariant and closed under negation, so 2S=S−S.

There is some (i,θ) in S with i a unit, since otherwise the word would repeat after the order-p translation in that coordinate. Fix this θ. CRT Galois automorphisms acting only on the p-primary roots send i to every unit. At odd p, differences of units are every residue: choose u avoiding both 0 and the desired difference modulo p. Thus every pure p^e frequency is visible in degree two. At p=2, differences of odd units give all even residues, i.e. every lower-order frequency; the top order is the only exception.

For this top 2-layer, there is an exact degree-two criterion: some prime-to-2 frequency θ must have supported i of both parities. If none does, each partial transform F_θ(x) gets multiplied by one sign under x↦x+2^(e−1). If the word is binary, reduce in the cyclotomic integer ring at an ideal over 2. Both signs become +1 and the odd-order Fourier matrix remains invertible (reduction preserves distinct odd-order roots, and M is a unit). Therefore all symbols agree mod 2 under this shift. Binary symbols distinct mod 2 must agree exactly, contradicting the least period. The same reasoning applies to any two distinct rational symbols by affine rescaling to {0,1} when speaking of spans of degrees *at most* k. It does not apply to three symbols with two equal mod 2.

For rational words, degree three always recovers the top 2-layer: take (i,θ),(i,θ),(i,−2θ), where i is odd, and use a Galois automorphism on only the odd-order roots to obtain the third supported pair. Their sum is (3i,0), of full 2-primary order. Galois conjugacy supplies all primitive pure characters. If no pure top appears at degree one or two, the exact required degree is therefore three. Absence from 2S alone does not rule out degree one: a pure alternating rational word is an example. All bounds use degrees at most the stated orders.

## Pair recovery and sharpness

Cross-correlation of lag features extracts the product of their shared Fourier coefficients times the unknown relative phase on that character. For each prime dividing d, choose a common pure character of order equal to the full p-primary component of d. Its relative phase determines s modulo that prime power. Combine by CRT. The previous degree bounds add across the two words, giving four on odd primes, and four/five/six on the 2-part according to alphabets. At a smaller shared exponent, the larger-period word has the needed frequency at degree two, so the order-three requirement can only be on a word whose top layer is the shared one. The bank need not use the same feature at every prime.

For sharpness with shared group of prime size, a mixed product cannot depend on s unless each side sees the shared nonzero frequency in its chosen degree. This is immediate by averaging over a common period. These cases give the stated universal lower bounds:

* Binary periods 6 and 10, each supported on {0,1}: equal slice counts mod 2 hide the shared order-two frequency from each word separately. Two factors on each side are necessary. For an odd shared group use periods 15 and 21, with each binary word supported on {0,1,2}; equal counts in the three slices hide both nonzero order-three frequencies.
* On Z/2×Z/M, M=3 or 5, take f(x,y)=(-1)^x(1_(y=0)−1_(y=1)). Its least period is 2M. Its one-factor support has odd parity and no pure parity frequency, because the y-mean is zero. Every two-factor feature is even. It therefore needs degree at least three to see the common parity phase. One such ternary word plus the period-10 binary word above requires order five; the two ternary words of periods 6 and 10 require order six.

This separates the field-level readout (rational Galois support) from alphabet reduction (modulo 2 equality). The final two necessary correlations are not consequences of tournament metagraph adjacency, although the invariant-versus-mark distinction carries over.

## Exact finite replay

The following code compares integer correlation arrays, not floating-point Fourier zeros. It tests the four sharp examples above as successive mixed orders are admitted.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const binary=(P,k)=>Array.from({length:P},(_,i)=>Number(i<k));
const ternary=M=>Array.from({length:2*M},(_,i)=>(i%2?-1:1)*(i%M===0?1:i%M===1?-1:0));
function minimal(f,g,max){
 const P=f.length,Q=g.length,d=gcd(P,Q),lcm=P*Q/d;
 const words=(n,k)=>k===0?[[]]:words(n,k-1).flatMap(a=>Array.from({length:n},(_,i)=>[...a,i]));
 let patterns=Array.from({length:d},()=>[]);
 for(let k=2;k<=max;k++){
  for(let a=1;a<k;a++)for(const L0 of words(P,a-1))for(const R of words(Q,k-a)){
   const L=[0,...L0];
   for(let s=0;s<d;s++){
    let c=0;
    for(let t=0;t<lcm;t++)c+=L.reduce((u,p)=>u*f[(p+t)%P],1)*R.reduce((u,q)=>u*g[(q+t+s)%Q],1);
    patterns[s].push(c);
   }
  }
  if(new Set(patterns.map(x=>x.join(","))).size===d)return k;
 }
 return Infinity;
}
const out=[
 minimal(binary(6,2),binary(10,2),4),
 minimal(binary(15,3),binary(21,3),4),
 minimal(ternary(3),binary(10,2),5),
 minimal(ternary(3),ternary(5),6)
];
if(out.join()!=="4,4,5,6")throw Error(out.join());
console.log(out);
```
