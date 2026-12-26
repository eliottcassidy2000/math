# Fixed 110 rail: exact binomial post-spill delay certificate

**PROVED**, positive ordinary Collatz with no marked-return restriction after the spill. An exact distribution of a certified lower bound on odd-step delay, not the law of the actual hitting time. This complements the [uniform completed-burst count](https://github.com/eliottcassidy2000/math/commit/e14b941b3f273c9bc30994b5aa03073749ace047) after the prescribed rail ends.

Let a≥1 be positive odd, n=4·8^ℓ a−5, ℓ≥1. The ℓ−1 initial 110 blocks are literal expanding returns, giving spill x=32a·9^(ℓ−1)−5. Define shortcut T(x)=x/2 if x is even and (3x+1)/2 if odd. An accelerated odd step goes from one odd state to the next.

Fix L≥7, take all ℓ∈[2^L,2^(L+1)) uniformly, and let K count the odd inputs among the first L+8 shortcut iterations from the spill. Then, *exactly on this ordinary positive-integer rail census*,
```
K = b_a + Binomial(L,1/2) in distribution,
b_a = 7,6,6,5 for a≡1,3,5,7 mod 8 respectively.
```
Every one of those L+8 shortcut steps remains strictly above the original source. At least K−1 complete accelerated odd steps have occurred before the end of the observed window. Hence for every fixed ε>0, all but at most 2^L exp(−2 ε²L) of those ℓ certify at least b_a−1+(1/2−ε)L further complete odd steps above n, with integers interpreted by rounding down.

In particular on a density-one subset of exponent indices ℓ, the post-spill delay is at least (1/2−o(1))log₂ℓ accelerated odd steps. The conclusion and the finite exception bound are uniform in the positive odd high coordinate a. This improves the logarithmic scale of a typical-index guarantee, but does not improve a deterministic every-index bound or reach a positive fraction of ℓ.

## Exact finite distribution

By LTE,
```
v₂(32a·(9^(ℓ−1)−9^(ℓ'−1)))=8+v₂(ℓ−ℓ')
```
for distinct ℓ,ℓ'. Thus as ℓ runs over any 2^L consecutive positive integers, its spill residues mod 2^(L+8) run exactly once over the class x≡32a−5 mod 256. This is a finite bijection, not an approximation of the distribution of positive integers by Haar law.

Use [THM-4634, the Terras parity-vector isometry](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/01-canon/theorems/THM-4634-collatz-parity-number-dictionary-irrationality-exponents-of-parity-vectors-and-jarnik-strata.md): the first k shortcut parities biject residues mod 2^k. For completeness, a specified parity word of length k has one such class by induction: each length-k class has two lifts differing by 2^k, whose kth shortcut states differ by 3^d, d the number of earlier odd steps, so their kth parities are opposed. The first eight parities on our class are fixed; the remaining L parities run through every binary word exactly once. Their count therefore has the binomial law; direct calculation on the four residues 32a−5 mod256 gives b_a as stated.

## Absolute source comparison

The spill obeys x+5=(9/8)^(ℓ−1)(n+5), hence x/n≥(9/8)^(ℓ−1). Each shortcut step retains ≥half the prior height, regardless of parity. For s≤L+8,
```
T^s(x)/n ≥ (9/8)^(ℓ−1)·2^(−s) >1
```
since ℓ≥2^L and (2^L−1)log₂(9/8)>L+8 for L≥7. Each ordinary intervening integer step between these shortcut states is also above n, since an odd multiplication only increases before division. Every odd input except possibly the last observed one is followed by another observed odd input, so at least K−1 completed accelerated odd steps occur while the height exceeds the original n. Hoeffding's bound for L fair bits gives the stated exception estimate; one may instead use exact binomial tails.

By taking ε_L→0 with ε_L² L→∞ (e.g. L^(−1/4)) and summing the geometric block sizes below a general cutoff, the exceptional fraction tends to zero across all positive ℓ. This is a density-one statement about the exponential rail index, not the natural density of all starting n.

The binomial law is sharp for this finite certificate: there is exactly one ℓ per block with all L free parities zero and exactly one with them all one. A fixed-source proof beyond this certificate must recover data not present in the original dyadic prefix. The observed (L+8) steps are only logarithmic in ℓ, not a positive fraction of the physical ascent length.

## Cross-topic and finite replay

- [October parity-number dictionary](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/01-canon/theorems/THM-4634-collatz-parity-number-dictionary-irrationality-exponents-of-parity-vectors-and-jarnik-strata.md) supplies the exact residue-to-parity map.
- [November parity factor complexity](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/session307_symmetry_and_collatz_20261113/PARITY_COMPLEXITY.md) uses actual parity words rather than an observer's enlarged set.
- The [marked bit crossover](https://github.com/eliottcassidy2000/math/commit/6f196985853a9e0ad5efcee305caf9fa1edefd12) prices growing read depth on ordinary sources. Here an LTE isometry gives a full finite block of bits exactly, not a random future on any one chosen endpoint.

Replay: exact modular parity words on L=7,...,12, a=1,3,...,15 (64,512 indices, zero discrepancies).
```js
function powmod(a,n,m){let v=1n;while(n){if(n&1n)v=v*a%m;a=a*a%m;n>>=1n}return v}
function odds(x,L){let r=0;for(let j=0;j<L;j++){if(x&1n){r++;x=(3n*x+1n)/2n}else x/=2n}return r}
function bin(n,k){let r=1;for(let j=1;j<=k;j++)r=r*(n-j+1)/j;return Math.round(r)}
let checked=0,fail=0;
for(const a of [1n,3n,5n,7n,9n,11n,13n,15n])for(let L=7;L<=12;L++){
 let Y=2**L,M=1n<<BigInt(L+8),v=powmod(9n,BigInt(Y-1),M),counts=Array(L+9).fill(0),b=odds((32n*a-5n+M)%256n,8);
 for(let l=0;l<Y;l++){let x=(32n*a*v-5n+M)%M;counts[odds(x,L+8)]++;checked++;v=v*9n%M}
 for(let j=0;j<counts.length;j++){let target=j>=b&&j<=b+L?bin(L,j-b):0;if(counts[j]!==target)fail++}
}
console.log({checked,fail});
```

## Exact next-block limitation and recovery with extra physical sources

Take an interval of M·2^L consecutive positive exponent indices, M≥1. Condition on the **entire** named (L+8)-bit parity prefix. By the LTE and Terras bijections this fixes exactly one exponent class modulo 2^L, with M consecutive lifts in the interval. For any k≥0, the next k parity bits run through a permutation of all Q=2^k residues as the lift index runs through any Q consecutive values: the same LTE raises the original spill precision by k and the parity isometry transfers it to the next bits. Thus the exact conditional TV to uniform equals s(Q−s)/(MQ), s=M mod Q. This does not require the next bits to be in numerical cyclic order; the permutation is enough. In particular M=1 gives 1−2^(−k), maximal finite-source concentration: every future read is fixed by the actual positive exponent representative once the full initial prefix is named. For Q≤M the error is at most Q/(4M). For arbitrary interval length each prefix has M or M+1 lifts with M=floor(Y/2^L); the same formula holds with its actual count. This is a precise joint original-source read budget, not a new bound on the distribution of actual long orbit delays.
