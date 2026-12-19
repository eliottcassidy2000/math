# Quadratic prime-offset words sustain the Gilbreath synchronizer

The fixed half-gap word (1,2,2,...) produces an ideal moving boundary of ones but requests a forbidden long progression of primes of step 4. The square-offset replacement is
```
positions: 0, 8, 18, 32, 50, 72, ...   (0 and 2j² for j>=2)
half-gaps:  4, 5,  7,  9, 11, ...
moving boundary: 4, 1, 1, 1, 1, ...
```
Indeed the first difference of the half-gaps is (1,2,2,...), and every nonempty prefix of that word has apex 1. This is the same constant-one forcing after the first append, with no local congruence obstruction at any finite length. Starting with an old edge of length n and cap H, the first update leaves the old-dependent suffix capped at max(H,4). Thus any initial segment with at least 1+(max(H,4)-1)n(n+1)/2 appends cools that suffix, and merges every parity-compatible family. The [sharper Pascal pulse bound](https://github.com/eliottcassidy2000/math/blob/bd164acf8ebd71dfc02f594a4df16b0b34599dad/research/gilbreath-universal-synchronizer-sparse-pascal-pulse-law.md) also applies starting after the first append.

## Admissibility and exact conditional realization

Modulo an odd prime p, all the offsets lie in the set of twice the squares, of size (p+1)/2<p. At 2 they are even. It was essential to skip 2: without the skip the half-gap row (1,3,5,...) has no sustained moving pulse. Thus one omission in the square labels changes the dynamics but leaves the local admissibility proof intact.

For any fixed finite truncation, the full prime-tuple conjecture gives infinitely many translates as *consecutive* primes. For clarity, give every unmarked integer offset between the endpoints its own auxiliary prime exceeding the span, and force the translate at that offset to be divisible by its assigned prime by CRT. Every marked offset remains nonzero at the auxiliary primes, while outside them the progression parameter permutes residues and the twice-square admissibility remains. Apply the conjecture to the resulting marked affine forms. Compare [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003): their unconditional theorem can select a subset of a sufficiently large tuple, not the exact fixed word used here. This is not a claim that the same word can be attached after any prescribed prime or any prescribed anchored state.

## Actual finite census

Among consecutive odd primes up to 10,000,000, the counts for the first 1, 2, 3, 4, 5 marked gaps are 42,352; 6,803; 535; 44; 1. No 6-gap prefix occurs in that range. Earliest starters are 89; 401; 19,301; 191,039; and 1,863,509, respectively. The last gives the literal six-prime block
```
1863509, 1863517, 1863527, 1863541, 1863559, 1863581.
```
Exact replay:
```js
const M=10000000, c=new Uint8Array(M+1);
c[0]=c[1]=1;
for(let i=2;i*i<=M;i++)if(!c[i])for(let j=i*i;j<=M;j+=i)c[j]=1;
const P=[];for(let i=3;i<=M;i+=2)if(!c[i])P.push(i);
const count=[],first=[];
for(let i=0;i<P.length;i++)for(let j=2;i+j-1<P.length&&P[i+j-1]===P[i]+2*j*j;j++){
 count[j-2]=(count[j-2]??0)+1;first[j-2]??=P[i];
}
if(count.join()!=="42352,6803,535,44,1"||
   first.join()!=="89,401,19301,191039,1863509")throw Error({count,first});
```

Three archive lenses: [square-sum boundary roles](https://github.com/eliottcassidy2000/math/commit/765f3eb596da2284bf1f2201e2b37fdc35ee6d71) motivate keeping the missing first square marked rather than treating it as a shift; [finite versus continuous phases](https://github.com/eliottcassidy2000/math/commit/6f7ba09a57e7a53e1d3936ff91bfd6026fd5b2aa) separate the generated forcing strip from the congruence addresses; [a wheel is not a section](https://github.com/eliottcassidy2000/math/commit/40e6a53a4a4b1e29c0540e5e786c0e4c0dd964e7) distinguishes admissibility from realization. Inputs: the [fixed cap-two word](https://github.com/eliottcassidy2000/math/blob/acafa63adcd8c2194768b30cb9469174899a7ae2/research/gauss-gilbreath-universal-cap-two-synchronizer.md) and [Weil's bounded-height midpoint refinement](https://github.com/eliottcassidy2000/math/blob/ac63bde7929823ded90138a5cf4cebda5b11a80f/research/weil-gilbreath-height-capped-synchronizer-logarithmic.md).
