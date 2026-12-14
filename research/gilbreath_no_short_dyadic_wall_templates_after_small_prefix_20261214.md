# A long wall suffix cannot fit any short dyadic template

Take the [unconditional power-mismatch filter](https://github.com/eliottcassidy2000/math/blob/170169272f3a012b04ff6f5be20c6cb1aeaf0b86/research/gilbreath_unconditional_power_mismatch_spectral_filter_20261214.md) as the analytic input; the [independent principal-pole proof](https://github.com/eliottcassidy2000/math/blob/f0a60f4a05f1bc59a691325f7da06fb5b2b2a742/research/ramanujan_gilbreath_unconditional_power_mismatch_principal_pole_filter.md) gives the same anchored power bound. The new transfer combines [curried Pascal inversion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) with a rank-offset version of exact de-drifting. It treats both colors and arbitrary bounded-period templates; it does not check integer wall heights.

## Shift the starting rank by at most a fixed multiple of the period

Write b_i for the parity of normalized gap (p_(i+1)−p_i)/2, with p_0=3. Fix C and A>1. Uniformly for starting rank a≤CP, a P-periodic stretch of b starting at a has length O_(A,C)(P^A). To verify the transfer from the cited filter, the prime signs on that stretch are Q-periodic for Q=2P, up to the last available full comparison. Let m be the mean of one complete sign period starting at rank a, and S(n) the signed count of the first n odd primes. The PNT in the two fixed progressions gives m=o(1) uniformly for a≤CP: it bounds each signed partial sum at an endpoint of rank O_C(Q) by o_C(Q), and the interval has Q ranks. For any rank inside the periodic segment,
```
S(n) − m n = S(a) − m a + S(a+j) − S(a) − m j,  0≤j<Q .
```
Using the cited O_η(x^(β+η)) bound for the race, all these terms are O_(η,C)(Q^(β+η)), since a+j=O_C(Q) and partial summation absorbs logs. Ranks before a satisfy the same estimate directly. Here β is the supremum of the real parts of mod-4 character zeros, as in the cited argument. Thus on assuming a stretch through rank Q^A, the same estimate for the weighted de-drifted race holds on exactly the same logarithmic filter window. The filter uses only that estimate, m=o(1), and the ordinary prime sums; none of its zero choices or tail estimates depends on a. It gives the same contradiction. Bounded P and a can be absorbed in the constant using Shiu's congruent-prime strings, as in the cited anchored proof.

## Consequence for short templates

Let W_i be the binary wall bit at depth i, so W_i=⊕_(j⊆i) b_j in bit-submask notation. The transform is its own inverse. Fix a binary template T of period q=2^ℓ, with arbitrary phase or initial q bits. Suppose W_i=T_i at every s<i≤N. Then D=W⊕T is supported in [0,s] on the observed prefix. The inverse transform of T has support in [0,q−1]: if index i has a set bit ≥ℓ, pair the submasks differing in that bit, which have identical template values and cancel. Therefore, for i≥q,
```
b_i = ⊕_(j⊆i, j≤s) D_j .
```
The right side has period P equal to the smallest power of two at least max(q,s+1). This is because every j≤s has only the log₂P low bits. Thus b is P-periodic on [q,N], and q≤P is exactly the range of the rank-offset estimate. It follows that
```
N−q = O_A(P^A),       hence       max(q,s+1) ≫_A N^(1/A).
```
In particular for every fixed ε>0, all sufficiently large N have **no dyadic template of period q≤N^(1−ε) that agrees with the whole wall from depth ⌈N^(1−ε)⌉ through N** (choose A>1 with A(1−ε)<1). This includes constants 0 and 1. Both wall bit values occur beyond N^(1−ε) below every sufficiently large N. It does not imply these occurrences have actual height 0 or 1, or bound gaps between successive occurrences by o(N).

## Finite check and boundary

For the first 65,536 wall bits (last depth 65,535), the longest suffix fitting a period-256 template has length 257. The analogous longest suffixes for periods 1,2,4,8,16,32,64,128 are 1,3,4,8,17,33,64,130. For a given q a suffix is feasible exactly when all its q-shift comparisons agree; this checks every template without constructing the set of templates.

The theorem supplies a template veto rather than another wall certificate. Height-five gets excluded late by combining the simpler constant-zero case with the separate sublinear timing bound. For higher tiers, the missing step is still a derivation that the actual candidate forces a short template over a long suffix or a comparably strong anchored condition.

```js
console.log((() => {
const N=65536,L=1000000,z=new Uint8Array(L+1),p=[];
for(let q=3;q*q<=L;q+=2)if(!z[q])for(let x=q*q;x<=L;x+=2*q)z[x]=1;
for(let q=3;q<=L&&p.length<=N;q+=2)if(!z[q])p.push(q);
if(p.length!==N+1)throw Error("short");
const b=Uint8Array.from(p.slice(1),(v,i)=>((v-p[i])/2)&1),W=b.slice();
for(let j=1;j<N;j*=2)for(let u=0;u<N;u+=2*j)for(let v=0;v<j;v++)W[u+j+v]^=W[u+v];
const a=[];
for(const n of [1024,4096,16384,65536]){let row=[];
for(const q of [1,2,4,8,16,32,64,128,256]){let k=n-1-q;while(k>=0&&W[k]===W[k+q])k--;row.push(n-1-k);}
a.push([n,row]);}
return a;
})());
```
