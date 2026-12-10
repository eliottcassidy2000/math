# Conditioning the saturated-outer Hamilton ensemble on its exact budget

[Kaczynski's fugacity ensemble](https://github.com/eliottcassidy2000/math/commit/e83d070386e4d23cebd7149603afe5b9a5e03467) gives essentially fixed-scale gap localization under a positive fixed fugacity. Keep exactly 2k middle swaps instead, and sample successful marked outcomes uniformly. For odd q=2h+1, the answer changes from a macroscopic one-sided law through exponential scaling and asymmetric geometric localization to three atoms at saturation.

## Four regimes

Let d be the directed difference from the first outer gap to the last. Write negative even offsets near the seam as d=q−2s (s≥1). Positive even offsets are d=2j.

1. **Fixed k≥0.** With probability tending to one the gap is on the d=q−2s branch, and s/h converges to Beta(1,k+1). This is a law on the macroscopic branch coordinate, not a claim that the shorter circular displacement always has the same sign.
2. **Growing but sparse k→∞, k/h→0.** The same branch has probability tending to one; ks/h converges to Exp(1).
3. **Interior k/h→α∈(0,1/2).** Set ρ=(1−2α)/(1−α). The limiting unnormalized weights at the lifted offsets are
       d=0:       1−(1−ρ)²
       d=−2s:     ρ^s   (s≥1)
       d=+2j:     c_j(1−ρ)ρ^j  (j≥1), c_1=3, c_j=4 for j≥2.
   Divide by 5ρ+ρ/(1−ρ). This agrees with the fugacity law at its corresponding mean density, but needs no fluctuating budget.
4. **Near saturation h−2k=o(h).** The masses at d=0,+2,−2 tend to 1/3, 1/2, 1/6; every other offset together has vanishing probability. When h is even and k=h/2≥2 these probabilities are exact already at finite h.

## Proof from exact finite odds

Set N=h+1−k and W=binom(N,k). [The coincident and odd gap counts](https://github.com/eliottcassidy2000/math/commit/446784faefcc1d8fc5ec6ce9a64b4ffef3679e51) and [Euler's even branch](https://app.slack.com/archives/C0CR5PHT4LR/p1796940282080309) give

    C = W − binom(N−2,k−2);
    O_s = binom(N−s,k)                               1≤s≤h;
    E_j = c_j binom(N−1−j,k−1)                       1≤j<h.

At d=2h there is a single exceptional repair only for k=1. For k≥1 the odd branch has total binom(N,k+1)=W(N−k)/(k+1), while the even branch has weight at most 4W+1 and C≤W. Thus the odd branch dominates exactly in both stated sparse regimes. Its conditional survival function for s≥a is binom(N−a+1,k+1)/binom(N,k+1) by the hockey-stick identity. For fixed k the product ratio at a∼xh tends to (1−x)^(k+1). For growing k=o(h), take a∼xh/k: Taylor expanding the log of the product yields −x+o(1), since a/h=O(1/k) and k/h→0. At k=0 the finite correction is obvious: the h odd-branch offsets each weigh one, and the coincident offset is the sole additional repair.

At interior α, for fixed s, O_s/W→ρ^s. For fixed j, E_j/W→c_j(1−ρ)ρ^j, since the first drop in the lower argument of the binomial contributes k/N. Also C/W=1−k(k−1)/(N(N−1)). Each of the two sequences after its first term is bounded by a geometric sequence with ratio uniformly below one, from the ratio of successive binomial terms. This allows normalization by summing all limiting weights and proves total variation convergence on the two lifted tails, interpreting wrap-aliases by their natural signed representatives.

Near saturation use O_1 rather than W as unit. Then C/O_1=(N+k−1)/(N−1)→2 and E_1/O_1=3k/(N−1)→3. From one step outward each additional term loses at least a factor O((h−2k+1)/h), apart from the bounded change 3 to 4. Thus the unnormalized limits are 2,3,1. At exact saturation the terms are respectively 2,3,1 and all others vanish. Conditioning on an exact budget therefore picks out information lost under a fixed positive fugacity.

## Exact replay

The following checks the branch and full-budget totals across 5,039 budgets and samples the approach to the boundary laws. The original census sources contain direct permutation replays.

```js
function C(n,k){if(k<0||n<k)return 0n;let s=1n;for(let j=1;j<=k;j++)s=s*BigInt(n+1-j)/BigInt(j);return s}
function counts(h,k){let A=Array(2*h+1).fill(0n);
 const N=h+1-k;
 A[0]=C(N,k)-C(N-2,k-2);
 for(let s=1;s<=h;s++)A[2*h+1-2*s]=C(N-s,k);
 if(k>=1){for(let j=1;j<h;j++)A[2*j]=BigInt(j===1?3:4)*C(N-1-j,k-1);A[2*h]=+(k===1)===1?1n:0n;}
 return A;
}
let number=0;
for(let h=2;h<=140;h++)for(let k=0;k<=h/2;k++){
 const N=h+1-k,A=counts(h,k),O=A.filter((_,i)=>i%2).reduce((a,b)=>a+b,0n);
 if(O!==C(N,k+1)-BigInt(k===0))throw [h,k];
 if(k>0){
 const T=A.reduce((a,b)=>a+b,0n);
 if(T!==C(h+2-k,k+1)+4n*C(h-k,k)-C(h-k,k-1)+BigInt(k===1))throw [h,k];
 }number++;
}
console.log(number);
for(const [h,k] of [[2000,1000],[2001,1000],[2500,1200],[1000,20],[1000,2]]){
 const A=counts(h,k);let T=Number(A.reduce((a,b)=>a+b,0n));console.log([h,k,...[0,2,2*h-1].map(i=>Number(A[i])/T)]);
}
```
