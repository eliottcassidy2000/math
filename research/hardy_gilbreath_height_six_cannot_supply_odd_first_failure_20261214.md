# A height-six seed cannot supply an odd first failure of Gilbreath

**Unconditional, all depths, actual consecutive primes.** If the *first* hot cell of the normalized prime-3 wall has an origin of height six, its height must be two. This excludes 6→3 for a first failure; it does not exclude 6→3 at a wall after a hypothetical earlier failure, and does not settle 6→2.

Use the [first-failure terminal collar](https://github.com/eliottcassidy2000/abstract-structures/blob/48e23da31407487d90471d63c7fcb572d6c5fba9/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md), [Gauss's forced row gcd](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md), and the [two-unit gate](https://github.com/eliottcassidy2000/math/blob/e7b8e2b5fa4951260f4d2d7339da3ac70227bcb6/research/hardy_gilbreath_two_unit_loss_mod_six_and_row_one_20261214.md). [Ramanujan](https://github.com/eliottcassidy2000/math/blob/3c3bfbc5474828a6371f85e951eed42a99cf68ca/research/ramanujan_gilbreath_two_toll_wheel_and_two_billion_scan.md) and [Cauchy](https://app.slack.com/archives/C0CR5PHT4LR/p1797268660636609) independently close 6→4 at every depth by the mod-five wheel. Arrivals of height at least five from a six are impossible since one pays positively at the first step and again at or after row two (whose wall begins with 1 and hence whose full cone gcd is 1). Thus the only possible odd height is 3.

## 1. The true terminal collar is period four

Suppose the first hot wall depth is n, its height is three, and it comes from six. Let s be the last earlier black depth and u=n−s. The first-failure strip in row s is (1,...,1,4); the final unit toll occurs there and the subsequent right-edge march pays zero. The cone of its 4 has top gaps at u,...,n. Getting from six to this four costs exactly two. The first toll is positive.

- If it is two, all intervening tolls are zero. The row-one slice of the cone of the 4 is divisible by 4, by the gcd identity. Thus its top parity word is constant.
- If it is one, the chosen seed interval has gaps (6,1) or (1,6). Let r be the row of the second unit toll (from row r to r+1). Before that toll the route is at height five with zero skips after the first. Every row-one entry in the corresponding parent support is divisible by 5. All its raw half-gaps are therefore 1 mod 5, using the initial two gaps as the anchor. If r≥3, the interval contains at least four consecutive gaps advancing by 2 modulo 5, so it contains prime 5. A prefix of at least four odd-prime gaps containing 5 necessarily contains 7→11, whose half-gap is 2, a contradiction. Hence r≤2. After this toll, the cone of the 4 has only zero tolls starting from row r+1, so its entire row-(r+1) slice is divisible by 4. The terminal top parity word consequently has binary Newton degree at most r≤2.

To be explicit, a word whose (r+1)-st forward differences vanish is the restriction of a binary Pascal polynomial of degree at most r. This follows by specifying its first r+1 entries and then applying the recurrence with unit final coefficient. Because Δ^4=1+S^4 in characteristic two, such a word extends periodically with period dividing 4. Denote an extension of our true collar to all integer positions by Q.

## 2. One-bit discrepancy would force a single Lucas word

Write b_i for the actual top parity, S for shift by one, and Δ=1+S. The observed wall bits through n−1 have last 1 at s. By inverse Pascal they determine a binary polynomial B of degree s which agrees with b_0,...,b_(n−1). At n the wall bit is 1 instead of the modeled 0, so b_n differs from B(n) by one (one diagonal coefficient of the Pascal transform).

On the s+1 consecutive positions u,...,n, B−Q is therefore (0,...,0,1). For s≥4, both summands have degree at most s. Uniqueness for s+1 consecutive values gives
```
 B(i)−Q(i) = binomial(i−u,s) mod 2,
 Δ^4 B(i)  = binomial(i−u,s−4) mod 2.
```
The binomial words here can be extended on the cyclic period equal to the least power of two above their degree; Lucas and Pascal hold also under shifts on that period. This avoids any convention about negative ordinary binomial indices.

No translate of a single Lucas word contains **both 11 and 101**. For an odd degree, all its ones occur at a single parity of the site, so 11 is impossible. For a positive even degree, the low bit is unconstrained, so all constant runs have even length on the dyadic period and no single zero can sit between ones. The degree-zero word is constant.

But the actual first 18 half-gap parities are 110101011101011110. The four-shift XOR of this prefix is 10001000101011, containing both 101 and 11. This is a prefix of Δ^4 B if n≥18, contradictions included. The early actual wall through depth 17 reads (1,0,1,1,1,1,1,1,0,0,0,0,0,0,1,1,0,1), verified below; thus n≥18 and s≥17, so the s≥4 hypothesis is automatic. No distribution hypothesis on primes is used.

## Replay

```js
const p=[];
for(let j=3;p.length<19;j+=2)if(p.every(q=>q*q>j||j%q))p.push(j);
let g=p.slice(1).map((q,i)=>(q-p[i])/2),a=g.slice(),w=[];
while(a.length){w.push(a[0]);a=a.slice(1).map((q,i)=>Math.abs(q-a[i]));}
const b=g.map(x=>x&1);
const y=b.slice(4).map((x,i)=>x^b[i]).join("");
if(w.join("")!=="101111110000001101" || y!=="10001000101011")throw Error([w,y]);
for(let degree=0;degree<128;degree++){
 const p=2**Math.ceil(Math.log2(degree+1));
 const z=Array.from({length:p},(_,i)=>+( (i&degree)===degree )).join("");
 const u=z.repeat(3);
 if(u.includes("11")&&u.includes("101"))throw Error(degree);
}
console.log({w,y});
```
