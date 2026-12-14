# A sharp small-prime cutoff for the two-unit ancestry gate

Start from [Hardy's two-unit gate](https://github.com/eliottcassidy2000/math/blob/e7b8e2b5fa4951260f4d2d7339da3ac70227bcb6/research/hardy_gilbreath_two_unit_loss_mod_six_and_row_one_20261214.md), the [row-gcd toll identity](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md), and [Ramanujan's prime-wheel timing bound](https://github.com/eliottcassidy2000/math/blob/3c3bfbc5474828a6371f85e951eed42a99cf68ca/research/ramanujan_gilbreath_two_toll_wheel_and_two_billion_scan.md). The strengthening uses consecutiveness to delete the small-prime exception rather than budgeting two copies of a full residue cycle.

Write G for a normalized starting height, H=G−2≥2 for the putative wall arrival, and r for the (row-indexed) last toll. The first toll and the one at r both equal 1; r≥2. The opening (G,G,1) up to reversal gives 3|G. Every gap in the supported row-zero packet for the carried G−1 at row r is 1 modulo G−1, since its row-one differences are all divisible by G−1 and it contains the twin gap. Let p be any odd prime factor of G−1, necessarily p≥5.

**The support cannot contain the prime p.** If p is an interior prime, its immediately preceding satisfying gap must be 2, since it is positive and less than p and is 2 mod p. Its immediately following gap must likewise be 2: Bertrand's postulate puts the next prime below 2p. This would make three primes p−2,p,p+2, impossible above 3. If p is the first prime, the first following gap is 2 by the same argument, and applying Bertrand at p+2 forces the second one to be 2 (the next other possible gap congruent to 2 mod p is 2p+2 by parity, already too large). The packet has at least two gaps, so this is again impossible. Finally if p is the last prime, the whole packet is at most p, but it contains an actual gap of size 2G>p. These cases exhaust the exception.

The successive prime residues in this packet advance by 2 modulo p without ever taking 0. It therefore has at most p−1 vertices, whereas the row-r apex has r+2 supporting prime vertices. Consequently **r≤p−3** for every odd p dividing G−1. The claim does not require any assumption on the parity of H or that this is the first wall failure.

## All-depth exclusions for odd as well as even arrivals

After the last toll, every row in the entire cone is divisible by H, by the row-gcd identity. So once the real anchored wall is known to equal *1* at one depth t≥p−2, this prime factor can never allow an exact-two-loss arrival at any depth at least t, for either parity of H. Combining one such depth with verified binary heights at earlier depths closes all depths.

- The wall already equals 1 at depth 3 (first four normalized gaps 1,1,2,1). Thus p=5 closes 6→4 and every other exact-two loss with G≡6 mod 30; this includes odd targets, for example 21→19.
- The replay checks all depths 0 through 16,383 and confirms the wall equals 1 at depth 16,383. Hence no exact-two-loss arrival at *any* depth is possible if G−1 has any odd prime factor ≤16,385. This includes arbitrarily large starting heights. For even targets an odd wall bit is enough, since H is even; for odd targets this stronger finite check of an actual 1 matters.

As a qualitative consequence for a fixed even G, these arrivals are eventually excluded without any fixed numerical cutoff. There are infinitely many odd wall bits. Otherwise the binomial inversion formula makes the half-gap parity tape periodic with some power-of-two period: each binomial coefficient modulo 2 from the finitely many surviving wall positions is periodic by Lucas. Taking cumulative sums then makes the odd-prime mod-4 tape periodic, with at most twice that period. [Shiu's theorem](https://doi.org/10.1112/S0024610799007863) supplies arbitrarily long consecutive strings entirely in each of the two reduced mod-4 classes, which no such periodic tape can realize. This qualitative argument alone says nothing about an eventual supply of actual wall ones for odd targets. Budget losses other than two remain unaddressed; in particular 6→2 and 6→3 are still possible as far as this argument goes.

## Replay (JavaScript)

```js
console.log((() => {
const N=16384,L=220000,z=new Uint8Array(L+1),p=[3];for(let j=3;j*j<=L;j+=2)if(!z[j])for(let k=j*j;k<=L;k+=2*j)z[k]=1;
for(let j=5;j<=L&&p.length<=N;j+=2)if(!z[j])p.push(j);
if(p.length!==N+1)throw Error("short sieve");
const g=p.slice(1).map((v,i)=>(v-p[i])/2),d=Int32Array.from(g);let last=-1;
for(let t=0;t<N;t++){if(d[0]>1)throw Error("orange at "+t);if(d[0])last=t;for(let j=0;j<N-t-1;j++)d[j]=Math.abs(d[j]-d[j+1]);}
return {N,lastPrime:p.at(-1),lastBlack:last,pCutoff:last+2,depth3:(g[0]^g[1]^g[2]^g[3])&1};
})());
```
