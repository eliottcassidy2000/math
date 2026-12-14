# A weighted wall error budget from prime-sign mismatch

The [prime-sign Hamming lower bound](https://github.com/eliottcassidy2000/math/blob/6a6ac5a6252b1df68c085d39a23807e1f2e4f7b8/research/gilbreath_prime_sign_hamming_distance_from_periodic_templates_20261214.md) is not an unweighted bound on half-gap discrepancies. Passing from a wall error directly to prime signs, however, gives an exact influence weight. This uses [Pascal inversion of short templates](https://github.com/eliottcassidy2000/math/blob/8560861b2e6f62570d20cbee39c8306045e9b005/research/gilbreath_no_short_dyadic_wall_templates_after_small_prefix_20261214.md) and [curried Pascal boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md).

## The sign column is a shifted Lucas column

Write W_j for the normalized wall parity, b_i for the top-gap parity, and c_i for the binary exponent of the mod-4 sign relative to p_0=3. Thus b is the Pascal inverse of W and c_i=⊕_(0≤u<i)b_u. Flipping wall bit j flips b_u by binom(u,j) modulo 2. The change in c_i is precisely
```
Σ_(u<i) binom(u,j) mod 2 = binom(i,j+1) mod 2 = [j+1 ⊆ i].
```
Hence on N=2^k consecutive signs beginning at rank zero, the exact influence of a single j≤N−2 is N·2^(-popcount(j+1)). At j=N−1 the first affected sign is outside the block. For several wall defects the changes combine by XOR, not sum; the sum of these weights is a safe upper bound and is exact for disjoint supports. This transfer is specific to the wall-to-prime-sign composition, not a claim that a single arbitrary gap edit has small influence.

## A lower bound on the weighted error budget

Fix 0<γ<1 and η>0. Let N=2^k, Q=2^floor(γk), and let T be any dyadic template of period q≤Q. Allow arbitrary discrepancies through wall index Q−2, and call D the discrepancy addresses j with Q−1≤j≤N−2. Then for all sufficiently large N, uniformly over these templates,
```
Σ_(j∈D) N·2^(-popcount(j+1)) ≫_(γ,η) N^(1/2−η).
```
To prove it, form a predicted wall word that copies all arbitrary early discrepancies, but agrees with T from Q−1 onward. The predicted prime signs from rank q onward are Q-periodic: the inverse transform of T is supported below q so its cumulative effect is constant past q, and the cumulative contributions from the early defects have j+1<Q. The actual and predicted signs differ only through the XOR of the later Lucas columns.

The Hamming bound remains valid if the sign-comparison window starts at a≤CQ, as in the [exact offset case](https://github.com/eliottcassidy2000/math/blob/8560861b2e6f62570d20cbee39c8306045e9b005/research/gilbreath_no_short_dyadic_wall_templates_after_small_prefix_20261214.md). Indeed if a Q-periodic competitor has E errors on floor(Q^A) ranks, then on the periodic segment after offset a,
```
S(n)−mn = S(a)−ma + O(E+Q^(β+ε)).
```
Here S is the actual prime-sign partial sum and m the competitor's exact mean. For remainders of length at most Q use the race bound out to rank a+Q=O_C(Q), and for n<a use the same bound directly. The endpoint relation, together with the PNT and E=o(Q^A), gives m=o(1). Thus the same spectral filter and parameters as in the Hamming proof apply. Apply this shifted version at a=q with A<1/γ arbitrarily close to 1/γ. The observed rank window fits inside N and forces ≫N^(1/2−η) sign discrepancies, using β≥1/2. The union bound over the Lucas columns completes the proof.

For example, if all exceptional addresses have popcount(j+1)≥(1/2+δ)k, at least order N^(δ−η) such addresses are needed. A few low-popcount defects may carry large influence; no general unweighted count follows. Nor is this an integer-height or toll bound.

## Checks

Exhaustive single-bit checks through k=8 test 87,380 entries against the shifted Lucas law. On the first 65,536 actual prime signs (using T=0 and Q=1,024), the predicted template has 32,035 disagreements and the separate column weights sum to 19,556,575. This large gap illustrates why counting without XOR cancellation is one-way.

```js
console.log((() => {
let checks=0;
for(let k=1;k<=8;k++){const N=2**k;for(let j=0;j<N;j++){
let c=0,w=0;
for(let i=0;i<N;i++){const b=(i&(j+1))===j+1?1:0;if(c!==b)throw Error(i);w+=c;c^=Number((i&j)===j);checks++;}
const pop=(j+1).toString(2).replaceAll("0","").length;
if(w!==(j+1===N?0:2**(k-pop)))throw Error(j);
}}
const N=65536,L=1000000,z=new Uint8Array(L+1),p=[];
for(let q=3;q*q<=L;q+=2)if(!z[q])for(let x=q*q;x<=L;x+=2*q)z[x]=1;
for(let q=3;q<=L&&p.length<=N;q+=2)if(!z[q])p.push(q);
const b=Uint8Array.from(p.slice(1),(v,i)=>((v-p[i])/2)&1),W=b.slice(),M=1024;
for(let s=1;s<N;s*=2)for(let j=0;j<N;j+=2*s)for(let i=0;i<s;i++)W[j+i+s]^=W[j+i];
let w=0,c=0,E=0;const word=new Uint8Array(M);
for(let j=0;j<M-1;j++)if(W[j])for(let i=0;i<M;i++)word[i]^=Number((i&(j+1))===j+1);
for(let i=0;i<N;i++){
 E+=Number(c!==word[i%M]);c^=b[i];
 if(i>=M-1&&i<N-1&&W[i])w+=N/2**((i+1).toString(2).replaceAll("0","").length);
}
return {checks,N,M,E,unionBudget:w};
})());
```
