# A genuine prime gap that copies an entire least-factor tape

The [fixed-mask logarithmic obstruction](https://github.com/eliottcassidy2000/math/blob/5c175f1b3c675a9bfb97a01867b3695f5d99bdfc/research/ramanujan_gilbreath_logarithmic_physical_factor_bank_and_prime_gap.md) can keep any one fixed admissible list beyond physical factor reach. A different choice of mask can grow all the way to **order log P / log log P hidden composite labels in one actual gap**. The construction preserves the entire least-factor tape of a smaller prime interval; specifically, every prime in that reference interval becomes a composite with that very prime as its smallest divisor.

Let R be any sufficiently large odd prime. There is a prime P with log P asymptotic in order to R such that, for every 1≤j≤(R−1)/2,
`least-prime-factor(P+2j) = least-prime-factor(R+2j)`.
Every tested P+2j is composite. Exactly π(2R)−π(R) of the tested labels are R-rough; they correspond to the primes strictly between R and 2R on the reference tape and have factor-sharing reach greater than R in half-distance. Thus the growing mask is order log P/log log P, inside a forward prime gap ≥R+1. No prescribed fold-selection or density conclusion follows.

## Copy all prime divisors of possible size, but replace the launch residue

Let Q be the product of primes up to 2R other than R. Set P≡R (mod Q) and P≡2 (mod R). This is a reduced residue class modulo the full primorial up to 2R. The second condition excludes P=R; the first then forces P≥R+Q, since Q>R and P is positive. On the other hand the least prime in this class is at most a fixed power of the modulus by [Linnik's theorem](https://arxiv.org/abs/0906.2749). The prime number theorem gives log Q~2R, so the selected launch has log P of order R both above and below, and the launches are unbounded as R grows.

For any j in the stated range, all divisibilities of the two labels by primes ≤2R besides R agree by CRT. The reference R+2j is strictly between R and 2R and is therefore not divisible by R. The transported label is not divisible by R either: its residue is 2+2j, an even integer in [4,R+1] and not a multiple of the odd prime R. So the full bank of divisibilities up to 2R agrees. The reference label has some least divisor in that bank; it is also the least divisor of the transported label, and is strictly smaller than the new label. When the reference is composite its least factor is ≤sqrt(2R)≤R, so exactly the reference-prime addresses give the hidden rough mask. This mask can be read using only the old scale; it need not match a declared arbitrary admissible mask.

Unlike the [private-divisor construction](https://github.com/eliottcassidy2000/math/blob/3a9ae16617a50e873bdd3b6057bb8bad22abc7ad/research/heraclitus_gilbreath_fixed_physical_factor_bank_density_20261214.md), the reference tape supplies all private divisors and all already-covered sites at once. The connection to the [Sierpiński covering archive](https://github.com/eliottcassidy2000/math/commit/2ee8db5170d084cfca1331b311eed027f2cc505d) is the moved mark: changing one modular launch condition makes a covering replay on a larger scale, without requiring the factor at one address to reappear in a bounded physical neighborhood. In the new tape the start is genuinely prime but all cloned positive addresses are genuinely composite. No claim is made about the sign of any Gilbreath gate, or about absence of nonlocal anchors.

## One nonlocal anchor still suffices

The same construction gives a hard separation between local reach and a prepared anchor. The entire primorial Q is already below P and shares a proper factor with every label in the corridor. For only the hidden labels, multiply the reference primes in (R,2R): the resulting anchor is still below P. This is the smallest possible single anchor for that submask, because the hidden labels are pairwise coprime (every nonzero difference is <R and every least factor >R), and any single cover must contain distinct prime factors, one at least as large as each corresponding least factor, so its size is at least the displayed product. This supplies an exact logarithmic locality obstruction alongside an exact one-anchor nonlocal solution, illustrating [the target-conditioned packing distinction](https://github.com/eliottcassidy2000/math/blob/1ae57fc84a1c2e00a1dc5a1908410f01503a0149/research/hardy_gilbreath_exact_late_corridor_anchor_packing_20261214.md). It is not a cheap algorithm to discover a mask or factor an arbitrary corridor.

Exact sample: the reference launch R=13 is cloned at prime P=17,161,003; P+4, P+6 and P+10 have least factors 17, 19 and 23, respectively. The replay checks the entire least-factor tapes for R=7,11,13,17.

```js

const primes=[2,3,5,7,11,13,17,19,23,29,31,37];
function least(n){if(n<2n)return 0n;for(let k=2n;k*k<=n;k+=k===2n?1n:2n)if(n%k===0n)return k;return n;}
for(let R of [7,11,13,17]){
 const Q=primes.filter(p=>p!==R&&p<=2*R).reduce((a,b)=>a*BigInt(b),1n),r=BigInt(R);
 let k=1n;while((r+k*Q)%r!==2n)k++;
 let P=r+k*Q;while(least(P)!==P)P+=r*Q;
 let hide=[];
 for(let j=1n;j<=((r-1n)/2n);j++){
  let m=r+2n*j,n=P+2n*j,l=least(m);
  if(least(n)!==l||l===n)throw Error("translated least factor");
  if(l===m)hide.push([String(n),String(l)]);
 }
 console.log({R,P:String(P),hide});
}
```
