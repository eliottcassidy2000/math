# Two dyadic bands per driver give a quantitative prime-side mass bound

The [prime-side divergence theorem](https://github.com/eliottcassidy2000/math/blob/346632633e1545853ef0d8e2ba933662ceab3b5d/research/gilbreath_reverse_pascal_prime_driver_binary_mass_diverges_20261214.md) used a 2-adic compactness argument. The [normal-word countermodel](https://github.com/eliottcassidy2000/math/blob/4f2cdfa9299ce8d22d370ca4c7d646ec3e521556/research/gilbreath_normal_residue_tapes_arbitrarily_slow_dyadic_radius_20261214.md) shows that local prefix statistics alone cannot make the rate fast. Here an explicit certificate with 2K disjoint bit bands forces more than K paid drivers at *every* subsequent prefix. On genuine primes, quantitative congruent-string bounds imply an unconditional iterated-log lower bound.

## The finite certificate

Write b_i for the odd-prime label bit mod 4, and c_(N,k) for its reversed Newton coefficients at prefix N as in the divergence note. Pascal inversion is

    b_i = XOR of [k is a submask of N−i] over k with c_(N,k)=1.

The possible k=0 contribution is constant and never distinguishes two labels. Each nonzero k counts one interior driver congruent to 2 mod 4.

A band [s,R) is certified by **four ordered disjoint constant blocks** of bits 0,1,0,1, each at least 2^s long, at indices below 2^R. Suppose 2K such bands have pairwise disjoint bit intervals in ascending order, all blocks already present by cutoff N0. Then for every N>=N0 there are more than K nonzero k.

Indeed, charge a mask k in band [s,R) only when it has a one bit there. The charge is the fraction 2^(−popcount(k mod 2^s)) of low residues satisfying its lower submask condition. On successive charged bands that popcount grows by at least one, so the total charge per mask is strictly less than 2. With at most K masks, one of the 2K bands has charge strictly less than 1. In that band choose a low residue of N−i outside every charged mask's admissible submask addresses; the union bound guarantees one. All charged masks are now zero, regardless of their high bits.

The threshold N mod 2^R splits indices below 2^R into at most two borrow classes for subtraction from N. The ordered block pairs (first,second) and (third,fourth) have disjoint spans, so at least one pair lies entirely in one borrow class. Pick one index in each block of that pair with the selected common low residue. Every uncharged mask sees the same low bits and identical high bits (same borrow), and has no one bits in the intervening band. Hence the two labels agree by Pascal inversion, contradicting their opposite block colors. This is a finite substitute for the limit argument and needs only the band certificate, not distribution hypotheses for the next primes.

## Rate available for actual primes

For fixed q=4, the quantitative Shiu bound, recorded in equation (1.1) of [Thorne's congruent-prime paper](https://arxiv.org/pdf/1201.5400#page=1) and originating in [Shiu's theorem](https://academic.oup.com/jlms/article-abstract/61/2/359/870705), implies that a run of length L in either reduced class can be found with starting prime at most exp(exp(C L^3)), after increasing the constant for small L. To see the loose exponent 3, set y=log log p in the displayed bound: y log log y/(log y)^2 >= y^(2/3) for sufficiently large y. Bertrand's postulate puts the run's final prime within a factor 2^L of the first. This step uses the bound on the location of a chosen run, not a claim that strings occur in every short interval.

Construct successive certificates greedily. Let s be the preceding band's R, chosen minimally to cover all prior indices. To find the next requested string strictly after an endpoint prime P, request a run of length P+2^s+1, and take its last 2^s entries: at most P primes are <=P. At the start of a new band, 2^s is at most 2(P+1), and it remains fixed while collecting all four blocks. Each requested length is therefore O(P) at the time of the request. The next endpoint is bounded by three iterated base-two exponentials of P once P exceeds a fixed constant. Thus the base-two iterated logarithm of the endpoint increases by at most a fixed constant (at most 12 per band after the initial constant). After 2K bands the cutoff T_K in prime *value* satisfies log* T_K <= 24K+O(1). Taking K a small fixed multiple of log* p_N gives

    #{right-edge even drivers = 2 mod 4} = Ω(log* p_N).

This rate is extremely slow and does not dominate actual next-prime gaps or settle each local suffix deficit. It strengthens mere unboundedness and specifies exactly which finite prime evidence certifies a uniform lower bound beyond that evidence.

## Example

For K=1 the two bands [0,3),[3,15) can already be located on the actual tape. In odd-prime zero-based indexes their blocks are (1),(2),(4),(6), then [1393,1400], [3873,3880], [18544,18551], [21353,21360]. The last prime is 241687. Hence those strings alone certify at least two paid drivers at every prefix ending there or later. This threshold is a certificate, not a claimed optimal first occurrence.

```js
function bands(bits,K){
 let s=0,at=0,out=[];
 for(let t=0;t<2*K;t++){
  const need=2**s;let blocks=[];
  for(let want of [0,1,0,1]){
   let run=0;
   while(at<bits.length){run=bits[at]===want?run+1:0;at++;if(run===need)break;}
   if(run!==need)return {out,blockedAt:at,need};
   blocks.push([at-need,at-1,want]);
  }
  let R=Math.ceil(Math.log2(at));if(2**R<at)R++;
  out.push({s,R,blocks});s=R;
 }
 return {out,cutoff:at-1};
}
function primeBits(limit){
 const c=new Uint8Array(limit+1),p=[],bits=[];
 for(let j=2;j*j<=limit;j++)if(!c[j])for(let i=j*j;i<=limit;i+=j)c[i]=1;
 for(let i=3;i<=limit;i+=2)if(!c[i]){p.push(i);bits.push((i>>1)&1);}
 return {p,bits};
}
const {bits,p}=primeBits(250000),a=bands(bits,1);
if(a.cutoff!==21360 || p[a.cutoff]!==241687 || a.out.map(b=>b.R).join()!=="3,15")throw Error("bands");
```
