# Fixed center three beats fixed center two in square-sum subdivisions

**Proved.** Let H_3(r) be the minimum maximum label of an induced subdivided r-star with center **3**, adjacent exactly when two distinct positive integer labels sum to a square. Then
```
H_3(r) ≤ (36/25 + o(1)) r².
```
This strictly improves the [sharp fixed-center-two coefficient 16/9](https://github.com/eliottcassidy2000/math/blob/ea90b44964f5357d20b2ae6ea984e641c7689211/research/square_sum_center_two_subdivided_star_sharp_16_over_9_erdos_20261214.md). It is not a lower bound for center three; the [unrestricted-center coefficient is one](https://github.com/eliottcassidy2000/math/blob/df1ce84961d2e01b9056bb59086d180a323cc1d3/research/square_sum_subdivided_star_free_center_sharp_constant_one_20261214.md). For the port-only strategy that certifies every class pair by a single modulus of the form 2^a3^b, the density 5/6 below is optimal. A pure power of two cannot certify density above 3/4 for **any** center.

## 1. A 5/6 port bank from one additional prime

Take all roots t that are even or not divisible by three, and label the port t²−3. Every such port meets center 3. For two ports the candidate square is t²+v²−6.

* If both roots are even, the candidate is 2 or 6 modulo 8. With one even root it is 3 or 7 modulo 8.
* If both roots are odd, they are both units modulo 3, so the candidate is 2 modulo 3.

Thus this set of five out of six residue classes is safe, including possible pairs within the same class. Using mod 2 alone could not give this density.

## 2. Put leaves on almost every one of these ports

Fix L≥3 and restrict to M/L≤t≤M. Choose a guard prime P>L in the class 7 modulo 24; quadratic reciprocity gives (6/P)=−1 and there are arbitrarily large such primes. Discard multiples of P, losing at most M/P+O(1) roots. With Q>P large but fixed in M, use a prime q∈[Q,2Q], gap h=Pq, and leaf
```
λ_t = 3 + h(2t+h).
```
Require 2t+h to have no prime factor at most R=2LPQ. This is exactly the rough prime-multiple gap condition in [the free-center construction, §3](https://github.com/eliottcassidy2000/math/blob/df1ce84961d2e01b9056bb59086d180a323cc1d3/research/square_sum_subdivided_star_free_center_sharp_constant_one_20261214.md#3-density-of-roots-admitting-a-gap): for each fixed P,L, all but an arbitrarily small fraction of roots not divisible by P admit a shift, for suitable fixed Q. Its proof by conditioning on small CRT classes, using Brun–Titchmarsh on differences of prime gaps, and taking a second moment does not use the chosen center or the port-conflict test. In particular it applies to this subset with at most the same absolute loss ηM+O(1).

A contact between leaf t and port at v requires g(2v+g)=h(2t+h) with g>0. The lower limit v≥M/L and upper limit t≤M give g<Lh≤R, as substitution of g=Lh already exceeds the largest right side. Roughness implies g|h. A proper divisor has h/g≥min(P,q)>L, so
```
v = (h/g)t + (h²−g²)/(2g) > M.
```
Hence g=h and v=t. This proves the intended incidence and rules out equality of two leaves corresponding to different ports. Leaves are 3 modulo P; their mutual sums and sums with the center are 6, a nonsquare modulo P. A leaf cannot equal a port because this would require t²≡6 modulo P. Center, ports and leaves are positive and distinct for large M. The ports lie below M²; leaves are O_(L,P,Q)(M).

The arm count is at least (5/6−1/L−1/P−η)M−O(1). The asymptotic order fixes L, then P and η, then Q before taking M→∞. Finally take L,P large and η small. Discard excess whole arms if needed. This proves 1/(5/6)²=36/25. No claim is made about every port admitting a leaf with a uniform bounded gap.

## 3. The exact scope of the modular obstruction

Call a root bank modulo N *certified* if a²+b²−2c is a nonsquare modulo N for every pair of admitted residue classes a,b, allowing equality of the classes. This is a sufficient criterion for infinitely many actual ports; it is not a necessary one.

**Powers of two, arbitrary center.** We may lift a bank to any higher 2-power without changing its density. If c is even, select the even subclass t≡0 modulo 4 when c≡0 modulo 4, or t≡2 modulo 4 when c≡2 modulo 4. Every root in this subclass has a local conflict with every odd root: their shifted square sum is 1 modulo 8, hence an odd square at all 2-power moduli. One must give up this entire subclass or the entire odd set, so the density is at most 3/4. If c≡3 modulo 4, pair the odd square classes r≡1 modulo 8 at modulus 32 by r↦2c+4−r. The paired sum minus 2c is 4 modulo 32, a square at higher 2-powers. If c≡1 modulo 4, instead pair at modulus 128 by r↦2c+16−r; the result is 16 modulo 128, again a square at every lift. The classes have equal weights. A fixed class of the involution cannot be used at all, and for each ordinary orbit of size two at most one side can be used. Thus at most half the odd roots remain, and even keeping all the even roots gives at most 3/4. Center two attains that density.

**Center three and moduli 2^a3^b.** Lift to a≥5,b≥1 if needed. Match each odd multiple-of-three root class to a different odd unit class as follows. On the 2-power component use any bijection realizing the permutation r↦10−r on the four odd square classes modulo 32; the shifted sum is then 4 modulo 32. On the 3-power component send t to t+1, injecting classes divisible by three into classes 1 modulo three. The shifted sum is 1 modulo three and is a square at every 3-power by lifting a simple root. Both local squares combine by CRT. This is an injective matching of forbidden pairs from the entire excluded 1/6 into the retained classes. A certified bank misses at least 1/6, and §1 attains 5/6. A congruence conflict need not be an actual integer square, so this matching cannot be used as a lower bound on H_3(r).

## Finite incidence replay

Use P=7, L=3 and Q=19. These fixtures test each actual incidence, not the density transfer.
```js
function fixture(){
const sq=n=>Number.isInteger(Math.sqrt(n));
const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const P=7,L=3,Q=19,guard=Array.from({length:2*L*P*Q+1},(_,i)=>i).filter(prime);
const gap=Array.from({length:Q+1},(_,i)=>i+Q).filter(prime).map(q=>P*q);
const out=[];
for(const M of [1800,2900,4500]){
 const V=[[3,-1]];
 for(let t=Math.ceil(M/L);t<=M;t++){
  if(t%6===3||t%P===0)continue;
  const h=gap.find(k=>guard.every(p=>(2*t+k)%p!==0));
  if(h===undefined)continue;
  const i=V.length;V.push([t*t-3,0],[3+h*(2*t+h),i]);
 }
 if(new Set(V.map(x=>x[0])).size!==V.length||V.some(x=>x[0]>M*M||x[0]<1))throw Error("labels");
 for(let i=1;i<V.length;i++)for(let j=0;j<i;j++)if(sq(V[i][0]+V[j][0])!==(V[i][1]===j))throw Error(JSON.stringify({M,i,j}));
 out.push((V.length-1)/2);
}
return out;
}
if(fixture().join()!=="708,1096,1656")throw Error("fixture");
```

## Addendum: a rate at the fixed center

The [physical-window prime-multiple gap sieve](https://github.com/eliottcassidy2000/math/blob/08055a3d48177f8504381d57bdc3c14751c46810/research/square_sum_subdivided_star_free_center_quantitative_20261214.md) strengthens the conclusion here to
```
H_3(r) ≤ (36/25)r² + O(r²/log log r).
```
Indeed take z=floor(log log M), L=floor(z/100), and choose one P=7 mod 24 in [4L,8L] for large M via the prime number theorem in this **fixed** progression. Thus P<z. Use Q=exp(log M/(200z)) and guard primes up to R=ceil(8PQL). These are exactly the physical-window sieve's parameters with ε=1/L: log R=log Q+O(log z), the small-prime modulus is at most a fixed power of log M, and P<z makes the same-residue condition on a pair of gaps simply q≡q′ mod ℓ for ℓ>z. The quoted proof therefore loses O(M/z) roots before intersecting with the independent bank, with no assumption on its distribution. The discarded bottom interval and multiples of P also cost O(M/z); no averaging over centers or conflict deletions are needed here. All leaves are O(PQM+(PQ)²)=o(M²). This supplies 5M/6−O(M/z) arms and hence the claimed one-sided rate on taking M=6r/5+O(r/log log r) with sufficient positive correction. This does not assert a matching lower bound for center three.
