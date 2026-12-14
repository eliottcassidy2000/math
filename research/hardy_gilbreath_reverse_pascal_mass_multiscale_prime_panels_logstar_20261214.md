# Opposite-color prime panels give a finite and quantitative reverse-Pascal mass bound

Strengthen [Riemann's compactness proof of divergent binary driver mass](https://github.com/eliottcassidy2000/math/blob/346632633e1545853ef0d8e2ba933662ceab3b5d/research/gilbreath_reverse_pascal_prime_driver_binary_mass_diverges_20261214.md). One can force a **specific band of valuations of a nonzero driver index** from three finite prime-label runs. Using [Maynard's theorem on dense strings, Theorem 3.3](https://arxiv.org/pdf/1405.2593) gives an unconditional rate: the number of actual interior right-edge drivers congruent to 2 modulo 4 is `Ω(log* N)` at **every** sufficiently large prime prefix index N. This is very weak relative to a possible next gap, but quantitative and uniform in the prefix. It does not follow merely from limiting prefix word frequencies.

## Finite address-band test

Take any binary input b and its reversed-prefix Newton support K_N as in the preceding note. Pascal inversion gives
```
b_i = XOR over k∈K_N of [k is a submask of N−i].
```
Suppose there are three disjoint increasing runs of b-labels, of colors 0,1,0 (or 1,0,1), each at least 2^s positions long, and their joint span in indices is less than 2^t. Place all three within the prefix ending at N. In each run pick an i with i≡N mod 2^s. The three reverse addresses x=N−i have zero bottom s bits and span less than 2^t, so at most one boundary between consecutive length-2^t blocks separates them. Two adjacent opposite-color addresses are therefore in the same high block.

Between that opposite-color pair, some term in the XOR changes. Its mask k has the bottom s bits zero, because the term must occur at one of those addresses. It also has a nonzero bit below t, because otherwise the term would depend only on the identical high block. Hence
```
some k∈K_N has s≤v₂(k)<t .
```
In particular k≠0. For a family of three-run witnesses with disjoint bands [s,t), the corresponding support slots must be distinct. The witnesses can be extremely far **before** N; every later N is covered because each constant run supplies all needed phases. This is an arithmetic address analogue of retaining both sides of a Sierpiński overlap: a nonzero label change must be paid on a bit scale where the two addresses actually differ.

## Quantitative actual-prime panels

Take b_i=(q_i−1)/2 mod 2 for odd primes q_i. Fix s and choose t≥ceil(exp(C·2^s)) for a sufficiently large absolute C. Put X=2^t and x successively equal to X^(1/8), X^(1/3), X^(3/4). In each of these three applications, [Maynard 3.3](https://www.cambridge.org/core/journals/compositio-mathematica/article/dense-clusters-of-primes-in-subsets/B49458BB98CB2D9C93ACF3BB09B4B08D) at q=4 supplies strings of at least 2^s consecutive primes in the chosen alternating classes 1,3,1. Specifically m=2^s−1 is within the theorem's c loglog x length range, and its denominator (2q)^(exp(C_1 m)) is ≤x^(1/10) for large C. There are more than x^(1/2) starts, so one starts above x^(1/2); it ends below x+O(log x). The three resulting blocks are strictly ordered and all lie before X, by the chosen separating exponents. Their index span is less than 2^t. This uses the cumulative theorem with its uniform length range; it does **not** assume its fixed-length short-interval version is uniform for growing lengths.

Starting from one sufficiently large fixed s_0, iterate s_(j+1)=ceil(exp(C·2^s_j)). The panel witnesses force distinct nonzero mask indices of valuations in [s_j,s_(j+1)) for each j with 2^s_(j+1)≤N. Each threshold increases log-star by at most a fixed constant (three steps of iterated log suffice up to an absolute additive constant). Therefore the number of available disjoint bands is Ω(log* N). The interior right-edge half-parities are exactly the nonzero-index Newton coefficients of b. This yields the assertion. The precise finite address-band test can also be applied to shorter, already verified panel banks without using this conservative scale recursion.

This does not prove the suffix *dominance* needed at every driver, compare the mass with the next prime gap, or distinguish height 1 from a larger odd height of the same residue. It supplies an explicit quantitative lower bound for the remaining binary budget rather than an all-depth gap result.

```js
let seed=4;const rand=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
function run(b,N){
 let w=b.slice(0,N+1).reverse(),sup=[];
 for(let k=0;k<=N;k++){if(w[0])sup.push(k);w=w.slice(1).map((x,i)=>x^w[i]);}
 return sup;
}
for(let z=0;z<80;z++){
 const b=Array.from({length:113},()=>rand()>>>31);
 b[0]=0;b[2]=1;b[4]=0;
 for(let g=0;g<3;g++)for(let j=0;j<8;j++)b[10+9*g+j]=g%2;
 for(let N=36;N<=112;N++){
  const S=run(b,N),v=k=>31-Math.clz32(k&-k);
  if(!S.some(k=>k&&v(k)<3)||!S.some(k=>k&&3<=v(k)&&v(k)<6))throw Error([N,S]);
 }
}
console.log("6160 finite blocking checks");
```
