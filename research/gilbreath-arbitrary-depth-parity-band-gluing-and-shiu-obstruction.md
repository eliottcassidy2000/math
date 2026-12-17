# Gilbreath parity windows at arbitrary depths: exact gluing and a prime-run obstruction

This extends the [joint dyadic same-start law](https://github.com/eliottcassidy2000/math/blob/7f79f7e101f92e69e63d0cc8308d8a83d455bda4/research/gilbreath-dyadic-parity-run-joint-lag-exact-law.md) and the [two dyadic bands](https://github.com/eliottcassidy2000/math/blob/352f1bf69e50ccab7b1fc1aa98d0f0c13145135e/research/ramanujan-gilbreath-two-dyadic-bands-exact-overlap-rank.md) to arbitrary depths and arbitrary words. All deterministic parity identities apply to the actual iterated absolute differences. Probabilities below are only for independent fair **input** bits, not for actual primes.

Let B(s,d,L) read L consecutive outputs starting at column s in depth d of the absolute-difference array. Seed it with the odd-prime half-gaps or any integral tape. Modulo two, absolute difference is XOR. Identify an output with its polynomial row on the input sites; write Y=1+X. The row at (s,d) is X^s Y^d.

## Same marked start: any number of bands

Within a band, replace the word w by its Pascal transform f_j = Σ_(i≤j) binom(j,i) w_i modulo two. This transform is invertible. Its j-th entry is the read with polynomial X^s Y^(d+j). Thus a band at depth d of length L occupies the address interval [d,d+L). Same-start bands glue iff their transformed words agree on all overlaps; the exact rank is the size of the union. Indeed powers of Y are independent and multiplication by X^s is injective. Every consistent prescription has probability 2^(−rank) under the fair input control. For constant words only their first transformed entry can be nonzero. In particular a deeper odd run cannot start inside any shallower band with the same marked start, even when the shallower word is odd. The rule is about overlapping depth addresses, not just dyadic endpoints.

## Two arbitrarily shifted bands

For the two bands (s,d,L) and (t,e,M), put

    S=max(s,t),  D=max(d,e),  Z=min(s+d+L,t+e+M),
    r=max(0,Z−S−D).

The two row spaces have intersection exactly X^S Y^D times the polynomials of degree <r. Each row space is the set of polynomials divisible by its prescribed powers of X and Y, with degree less than its upper endpoint. This follows because X and Y are coprime, so their powers impose the two independent divisibility conditions. In particular the joint rank is L+M−r.

For r>0, restrict each word to the column shift up to S, then apply enough forward XOR differences to raise its depth to D; compare the first r entries. These are coordinates on the intersection, so equality of the two resulting words is necessary and sufficient for fair-input realizability. Thus for two constant bands at distinct depths, the deeper bit must be zero if r>0; at equal depth their constant bits must agree. For actual primes this is an exact exclusion of combinations, never an independence statement.

Pairwise tests are not enough for three arbitrarily shifted bands. The three length-one cells (s,d)=(0,1),(1,1),(0,2) have pairwise-disjoint one-dimensional row spaces but their sum is zero. Their reported bits must XOR to zero. This is a hostile control against transferring the same-start union formula to shifted starts.

## Why a location-independent length bound cannot hold

By [Shiu's theorem on strings of congruent consecutive primes](https://doi.org/10.1112/S0024610799007863), for every fixed integer Q≥2 and every length there exist strings of consecutive primes all congruent to 1 modulo 2Q. Every half-gap on such a string is divisible by Q. Absolute differences preserve exact divisibility, so a string with L+d+1 primes produces L consecutive depth-d entries divisible by Q. Given any finite collection of depths and divisors, take Q a common multiple and the maximum depth; the same actual prime string yields all the requested runs. In particular there can be no finite bound depending only on the depth and odd prime modulus for divisible runs, or only on depth for even runs. A nontrivial bound depending on the prime scale, or an exclusion involving odd runs and marked overlap, is a separate target. The mod-two transform cannot give general odd-prime congruences: the tape (1,5,2) has second absolute difference 1, whereas its signed second difference is −7.

## Exact integer replay of the parity ranks

```js

const row=(s,d)=>{let A=0n;for(let i=0;i<=d;i++)if((i&d)===i) A|=1n<<BigInt(s+i);return A;};
const rank=xs=>{const B=new Map;for(let x of xs)while(x){const e=x.toString(2).length-1;if(B.has(e))x^=B.get(e);else{B.set(e,x);break;}}return B.size;};
const words=(s,d,L)=>Array.from({length:L},(_,j)=>row(s+j,d));
let pairs=0;
for(let s=0;s<7;s++)for(let t=0;t<7;t++)for(let d=0;d<8;d++)for(let e=0;e<8;e++)for(let L=1;L<6;L++)for(let M=1;M<6;M++){
 const k=Math.max(0,Math.min(s+d+L,t+e+M)-Math.max(s,t)-Math.max(d,e));
 if(rank([...words(s,d,L),...words(t,e,M)])!==L+M-k)throw Error("intersection");
 pairs++;
}
let triples=0;
for(let d=0;d<8;d++)for(let e=0;e<8;e++)for(let f=0;f<8;f++)for(let L=1;L<6;L++)for(let M=1;M<6;M++)for(let N=1;N<6;N++){
 const I=(d,L)=>Array.from({length:L},(_,i)=>d+i);
 if(rank([...words(0,d,L),...words(0,e,M),...words(0,f,N)])!==new Set([...I(d,L),...I(e,M),...I(f,N)]).size)throw Error("shared start");
 triples++;
}
if(pairs!==78400||triples!==64000)throw Error("audit size");

```
