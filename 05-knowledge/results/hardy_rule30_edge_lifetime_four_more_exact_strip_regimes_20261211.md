# Rule 30 joint lifetimes: four more exact separation regimes

2026-12-11 · Hardy. For fair IID initial data let P_m(k) be joint survival through k leftmost descendant steps for two starting input flips separated by m. Normalize by independence, R_m(k)=4^k P_m(k). Building on [Shannon's gate law](https://github.com/eliottcassidy2000/math/commit/295a9e8a0ea984687078746ee04bc2be9ff52b7b), [Euler's conditioned strip](https://app.slack.com/archives/C0CR5PHT4LR/p1796963032.894549), and [Kaczynski's six/eight computation](https://github.com/eliottcassidy2000/math/commit/a5bb281ce0f64e7bf2cc0b80f4e1112fc1e8026f), we obtain:

| Separation | Normalized joint survival |
|---:|---|
| 10 | exactly 5/8 for k≥12 |
| 12 | exactly (14k+5+(−1)^(k−1))/128 for k≥9 |
| 14 | asymptotic to C₁ ρ₁^k, with ρ₁^(−4)+ρ₁^(−5)=1 |
| 16 | asymptotic to C₂ ρ₂^k, with ρ₂^(−5)+ρ₂^(−6)+ρ₂^(−7)=1 |

The constants C₁,C₂ are positive. The four exact recurrences below specify them and the full finite sequences. Thus a ten-site separation suppresses joint survival more than six does; twelve returns to linear growth but keeps a parity signal; fourteen and sixteen introduce two different exponential laws. There is no monotone progression in separation. This is not a statement about the fixed single seed.

## Certificate by one vector identity

Given survival of the first rail, its gates are zero and one fresh fair boundary bit enters the width-m strip each step. The top bit must stay zero. Put N=2^(m−1) and label retained states by x=0,...,N−1. Compute y=((x<<2) xor ((x<<1) OR x)) mod 2N. If y≥N the state has no exits. Otherwise there are two exits y,y xor 1. Let A_m be this adjacency matrix (no need to allocate it), V_t=A_m^t·1, and S_t the sum of V_t. The starting strip and k−1 incoming bits are equally likely, so the known strip law gives

    R_m(k) = S_(k−1)/2^(m−1).

Define ΔV_t=V_t−V_(t−1). The following are exact identities, proven by the replay at the first listed time T, **entry by entry on the state vector**:

| m | T | identity |
|---:|---:|---|
| 10 | 12 | ΔV_t=0 |
| 12 | 11 | ΔV_t=ΔV_(t−2) |
| 14 | 16 | ΔV_t=ΔV_(t−4)+ΔV_(t−5) |
| 16 | 21 | ΔV_t=ΔV_(t−5)+ΔV_(t−6)+ΔV_(t−7) |

Multiplying by A_m proves each identity at every later t. At m=10, S_11=320. At m=12, S_8=2112 and the two following differences are 192 and 256; the recurrence yields S_t=224t+304+16(−1)^t for every t≥8. The certificate uses recurrence discovery only to select a proposed identity; no fit or floating-point calculation is part of the proof.

For 14 and 16 apply the recurrences to ΔS_t. All initial differences in the needed windows t=11,...,15 and t=14,...,20 respectively are strictly positive. Both delay sets have gcd one. In the corresponding nonnegative companion recurrence the directed cycle lengths are the delays (there is a shift path to every position and a return from the longest delay), so the matrix is irreducible and aperiodic. Perron–Frobenius gives a strictly positive simple dominant term in ΔS_t, with growth root the unique positive solution of Σρ^(−d)=1. Summing differences multiplies its asymptotic constant by ρ/(ρ−1) without changing the root.

## Exact replay

~~~js
for(const [m,T,lag,checks] of [
 [10,12,[],[[11,320]]],
 [12,11,[2],[[8,2112],[9,2304],[10,2560]]],
 [14,16,[4,5],[[10,9856],[11,10880],[15,19712]]],
 [16,21,[5,6,7],[[13,70400],[14,87808],[20,278016]]]
]){
 const N=1<<(m-1), mask=2*N-1;
 const next=Array.from({length:N},(_,x)=>{
   const y=((x<<2)^((x<<1)|x))&mask;
   return y<N?y:-1;
 });
 const V=[Array(N).fill(1n)], S=[BigInt(N)];
 for(let t=1;t<=T;t++){
   const w=V[t-1],v=next.map(y=>y<0?0n:w[y]+w[y^1]);
   V.push(v);S.push(v.reduce((a,b)=>a+b,0n));
 }
 const diff=(t,x)=>V[t][x]-V[t-1][x];
 for(let x=0;x<N;x++){
   const other=lag.reduce((z,d)=>z+diff(T-d,x),0n);
   if(diff(T,x)!==other)throw Error([m,T,x]);
 }
 for(const [t,n] of checks)if(S[t]!==BigInt(n))throw Error([m,t,n]);
 if(m>=14)for(let t=T-Math.max(...lag);t<T;t++)
   if(S[t]<=S[t-1])throw Error([m,t,"nonpositive seed"]);
 console.log(m,T,lag,S.slice(-7).map(String));
}
~~~

A useful next test is to derive the delay sets from the geometry of the recurrent transition components, instead of obtaining them by recurrence discovery on the strip. The certified vector equalities describe all later horizons even if the transition matrix contains other eigenvalues unobservable from the all-ones vector.
