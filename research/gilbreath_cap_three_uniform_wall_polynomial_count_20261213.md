# Cap-three uniform wall law without enumerating parity words

The [record-window fibre count](https://github.com/eliottcassidy2000/math/commit/45bac72be2bebd4609d77bbffa1b30f640a92088) counts extensions for one fixed parity word and bounds the infinite law by enumerating all words of length 25. Combining it with the [record-zero interval inverse](https://github.com/eliottcassidy2000/math/blob/7320486a37ec4be8dd7ed64c4d41b10cb97b17b2/research/gilbreath-cap-three-wall-fibres-record-zero-runs.md) gives a direct polynomial arithmetic count for all words at once. Uniform, independent top heights 0 through 3 are the model, not actual primes.

Let C(w) count top prefixes realizing a safe binary wall word w. Let H(n,L) be the sum of C(w) over length-n words ending with exactly L zeros; L=n is the all-zero word. Write S(n)=Σ_L H(n,L). Then H(0,0)=1, H(n,n)=1, and H(n,0)=2S(n−1)−1. The −1 accounts for the all-zero parent: its first 1 forces a single middle mark rather than allowing both choices.

For 1≤L<n set k=n−L (the length of the prefix ending at the last 1). The record rule gives

    H(n,L) = 2H(n−1,L−1) − E(n,L).

The fixed-word loss is the fibre of its first L−1 bits whenever the *new* trailing run of L zeros is the first run reaching L. Equivalently the first k bits end in 1 and contain no run of L zeros. This is why an older record is no obstacle unless it is already as long as L: the required threshold tracks only the new record, not all historical record positions.

* If k≤L−1, the earlier prefix is itself shorter than L, so the no-run condition is automatic. The first L−1 bits already contain its last 1 and have trailing run L−1−k. Appending the remaining prescribed zeros is unique. Thus E(n,L)=H(L−1,L−1−k).
* If k≥L, choose a weighted prefix of L−1 bits with trailing-zero length h. Its size alone makes it free of L-runs. Complete it to the last 1 in d=k−L+1 steps, avoiding L zeros, and then append L zeros. Let F_L(d,h) count the permitted completions ending in 1. Then E(n,L)=Σ_h H(L−1,h) F_L(d,h). This uses only the trailing state h, not the entire marked prefix.

The continuation count has F_L(1,h)=1 for 0≤h<L and

    F_L(d,h)=F_L(d−1,0)+1_{h+1<L} F_L(d−1,h+1)    (d>1).

The two cases include L=1 with empty prefix. Precompute d only up to N−2L+1. The H and F tables use O(N³) arithmetic operations with exact O(N)-bit-scale counts; no linear bit-time claim. The compression is the same carrier distinction as in the [marked finite-window inverse](https://github.com/eliottcassidy2000/abstract-structures/commit/02727e35db78ff1688335a9953ee629df799b176): keep the recent trailing state that is sufficient for extension, not the whole list of earlier choices. Here the later loss can read an earlier weighted prefix, so this is not a fixed-state approximation.

## Certified benchmark

The recurrence exactly reproduces S(25)=233302453256818 from the parity-word traversal. At N=100 it gives

    S(100)=332980340292182708330631411619094580119660736318349545960788.

Divide by 4^100 and use the independent [tail bound in the record-count note](https://github.com/eliottcassidy2000/math/commit/45bac72be2bebd4609d77bbffa1b30f640a92088), (2/3)4^(−N)+(N+1)2^(−N−2). Outward decimal rounding yields

    0.20721417448656548963013760352218 < P(binary forever)
                                       < 0.20721417448656548963013760354211.

The interval width is below 2×10^(−29). No random samples, asymptotic heuristics, or explicit 2^100-word traversal enter the count.

```js
const N=100,F=[];
for(let L=1;2*L<=N;L++){
  F[L]=[null,Array(L).fill(1n)];
  for(let d=2;d<=N-2*L+1;d++){
    const v=F[L][d-1];
    F[L][d]=v.map((_,h)=>v[0]+(v[h+1]??0n));
  }
}
const H=[[1n]],S=[1n];
for(let n=1;n<=N;n++){
  const a=Array(n+1).fill(0n); a[0]=2n*S[n-1]-1n; a[n]=1n;
  for(let L=1;L<n;L++){
    const k=n-L;
    const loss=k<=L-1 ? H[L-1][L-1-k]
      : H[L-1].reduce((t,v,h)=>t+v*F[L][k-L+1][h],0n);
    a[L]=2n*H[n-1][L-1]-loss;
  }
  H[n]=a; S[n]=a.reduce((t,v)=>t+v,0n);
}
if(S[25]!==233302453256818n)throw Error("independent check");
const scale=10n**32n, den=3n*4n**BigInt(N), U=3n*S[N];
const tail=2n+3n*BigInt(N+1)*2n**BigInt(N-2);
const lo=(U-tail)*scale/den, hi=(U*scale+den-1n)/den;
console.log(String(S[N]),String(lo),String(hi));
```
