# Even alternating-repunit threshold, exact plateau fibers, and full binary-radix spectrum

2026-12-22. Extend [Hadamard's all-lane odd threshold](https://github.com/eliottcassidy2000/math/commit/bf14cca6889ad0c51d07932da1bc58362377dd24). For radix b>=2, r>=1, define F(t)=sum product binom(m,k_i) over sum k_i b^i=t mod (b^r+1); C=binom(m,floor(m/2)). The earlier monotone anti-trace proof applies verbatim to even m, since the only ingredient is binomial log-concavity.

**All-even threshold.** For even m=2s, the maximum residue-row mass A_b(m)=C whenever m<=2b-2. A residue contains at most two weights; if two, their sum by symmetry is A_i+A_j for A_l=binom(2s,l) and i+j=2s-b<=s-1. The latter is at most 1+A_(i+j). Here is the even counterpart of the odd binomial increment comparison. Put D_l=(2s-2l-1) A_l/(l+1). For 0<=u<=v and u+v<=s-2,
    D_v/D_u >= ((2s-2v-1)(v+2)(v+3))/((2s-2u-1)(u+2)(u+3)).
Indeed the product of successive binomial ratios is bounded below by product_(a=u+1)^v (a+3)/a since a<=s-1. The remaining ratio is minimized at s=u+v+2, and there it is at least one since (x+2)(x+3)/(2x+3) is increasing on x>=0. Thus moving a split of fixed n=i+j<=s-1 toward an endpoint increases the sum, proving the bound. Finally 1+A_(s-1)<=A_s (strict unless s=1). Singleton rows attain C. Consequently for r>=2 max F=C^r up to m=2b-2. At every even m>=2b, the all-central vector k_i=s and the alternate vector k_0=s-b, k_1=s+1 have the same integer sum, yielding strict excess. For r=1 the direct row modulus is b+1, so the corresponding even threshold starts at 2b+2.

Combined odd/even result: for r>=2 the first strict excess is m=2b-1 on odd m and m=2b on even m. For r=1 the first excess is 2b+1 odd and 2b+2 even.

**Exact plateau multiplicities.** In either plateau, the maximizing residues are *precisely* the central lane vectors: 2^r distinct residues if m is odd, one if even. To see this when m>=b-1 and r>=2, revisit the normalized monotone anti-trace. If F=C^r, equality must hold in the bound on every positive anti-return path, in particular every row mass on such a path must equal C. The binomial pair-sum inequalities are strict for all dual-entry rows on these plateaus except b=2,m=2 (handled below). So each such row contains a single central k and its normalized transition is deterministic. Then the sum of anti-return probabilities <=1 admits precisely one anti-return path, and it consists entirely of central k-values. Conversely every central lane vector attains C^r. Central words have distinct residues: their differences are {-1,0,1}, the leading-place difference exceeds lower-place tail for b>=2, and the total span <=(b^r-1)/(b-1)<b^r+1. When m<b-1, direct radix injection suffices. For r=1 apply the same strict dual-row inequality with modulus b+1.

**Full all-r all-m binary solution.** For b=2 put B=2^r. The m bits in every lane can be viewed as m ordinary B-valued words, each taking values 0,...,B-1 independently; the convolution is in the cyclic group of order B+1. In its group algebra let J be the all-ones vector and delta_B the missing point. Then
    F = (J-delta_B)^m
      = ((B^m-(-1)^m)/(B+1)) J + (-1)^m delta_(mB mod B+1).
The calculation uses J^2=(B+1)J and translation invariance of J. Thus every binary residue fiber is the same except one. For odd m the exceptional fiber is deficient by one (the other B fibers are maximal); for even m it is larger by one (the unique maximum). This includes b=2,m=2, which closes the exceptional equality in the even row inequality. At m=3 the maximum is B^2-B+1, e.g. 13,57,241 for r=2,3,4. In decimal-like radices the first-excess imbalance is quite different, so the binary convolution is a genuinely special algebraic microcosm.

Finite exact convolution tests for every b=2,...,8,r=1,...,4,m=1,...,2b+3 checked 238 plateau maximum-and-multiplicity statements and 126 strict-excess statements; all passed.

```javascript
function binom(n){let a=[1n];for(let k=1;k<=n;k++)a.push(a.at(-1)*BigInt(n-k+1)/BigInt(k));return a}
function calc(b,r,m){
 let M=b**r+1,a=binom(m),C=a[Math.floor(m/2)],f=Array(M).fill(0n);f[0]=1n;let p=1;
 for(let i=0;i<r;i++){
  let g=Array(M).fill(0n);
  for(let t=0;t<M;t++)if(f[t])for(let k=0;k<a.length;k++)g[(t+k*p)%M]+=f[t]*a[k];
  f=g;p*=b;
 }
 let max=f.reduce((a,b)=>a>b?a:b);
 return {max,C,ct:f.filter(x=>x===max).length};
}
for(let b=2;b<=8;b++)for(let r=1;r<=4;r++)for(let m=1;m<=2*b+3;m++){
 let x=calc(b,r,m),threshold=r===1?2*b+2:2*b,first=m%2?threshold-1:threshold;
 if(m<first){if(x.max!==x.C**BigInt(r)||x.ct!==(m%2?2**r:1))throw Error("plateau")}
 else if(x.max<=x.C**BigInt(r))throw Error("excess");
}
```

Three older mechanisms: [central-binomial arithmetic edge](https://github.com/eliottcassidy2000/math/commit/8f9a8cc715ad36ea8f67272e95957befe40504e6) motivates retaining the exact extremal central coefficient; [antipodal contact-word height inversion](https://github.com/eliottcassidy2000/math/commit/828ee42007e43db0f66b9bbaf26da042e4041da1) is the combinatorial reflected-return analogue; [C5 tournament group-algebra character bridge](https://github.com/eliottcassidy2000/math/commit/072cd911c3a6c36b9b040c9d142bb21b8baf1d55) suggests the all-ones plus missing-character decomposition used literally for the binary fiber. This is a complete carry plateau and binary-radix result, not a pi-specific digit theorem.
