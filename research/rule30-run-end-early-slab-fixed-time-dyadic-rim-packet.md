# A common-time packet for the early Rule 30 run-end sources

The [marked source-row test](https://github.com/eliottcassidy2000/math/blob/f5e9e959ca3bdd78d265c856214291b393a1539f/research/rule30-actual-run-end-rule90-marked-shell-witness.md) distinguishes two equal populations at the same propagation age. Here the first M actual run-end source rows are added at **one common stationary-center time**. They have an exact silent interval before each large dyadic boundary, then supply an invertible projection of the two actual rims. In particular the very first two common-time offsets have contributions:

    time             2P+1            2P+2
    even M            1               0
    odd M             0               1

Here M≥2 and P≥M is a power of two. These are the early-source bits, not the full impulse center.

## Exact sum and the quiet interval

Let A=X+X⁻¹ over F₂, u_M be the actual Rule 30 impulse row, and e_s the old row's right ends at time s. The early source sum at absolute time T≥M is

    E_M(T) = [X^0] A^(T−M) (u_M − A^M).

This follows by expanding u_(s+1)=A u_s+e_s and telescoping, using u₀=1. Both actual outer cells at ±M are 1, so they cancel from u_M−A^M. The remaining support has radius less than M. At T=2P+k the age is 2P−q with q=M−k. If P+M≤T≤2P and q≥1, the [single-source Lucas gate](https://github.com/eliottcassidy2000/math/blob/f5e9e959ca3bdd78d265c856214291b393a1539f/research/rule30-actual-run-end-rule90-marked-shell-witness.md) requires radius at least q≥M, so every early term cancels. At the degenerate endpoint q=0, possible when M=P, A^(2P)=X^(2P)+X^(−2P) would likewise give zero; the stated quiet interval itself always uses q≥1.

For 0≤j<M write w_j=u_M(−M+j)+u_M(M−j). For 1≤k<M the same gate selects precisely

    E_M(2P+k) = XOR of w_j for 1≤j≤k, j≡k mod 2,
                 and ((k−j)/2) AND (M−k−1) = 0.

Thus even at an arbitrary, not necessarily dyadic, cut M the coefficients are triangular with diagonal one. The packet recovers the folded rim vector, not the individual rims. The early first arrival is at 2P+1 for even M and at 2P+2 for odd M≥3: on the left, j=1 is 1 after time 1 and j=2 is 0 after time 2; on the right these two near-edge bits are both 0 at even times and 1 at odd times. For M=2, the offset k=2 itself is beyond the stated triangular band. It also gives zero directly by the age-2P formula. The inherited linear impulse contribution, separate from this early sum, has zero center at all these offsets.

## Dyadic cuts give the Rule 90 clock, and connect to Rule 150's clock

If M is dyadic, the low digits of M−k−1 complement k. With W(z)=Σ w_j z^j the packet equals

    E_M(2P+k) = [z^k] (1+z²)^k W(z),   0≤k<M.

For the formal untruncated transformation put g=t(1+g²); then its generating series is F₉₀(t)=W(g). To see this, write the coefficient sum as the constant term of W(z)/(1−t(1+z²)/z) and substitute z/(1+z²) as the local coordinate; the derivative of z² vanishes in characteristic two, leaving residue W(g). Its inverse is W(z)=F₉₀(z/(1+z²)). The [marked Rule 150 two-rim transform](https://github.com/eliottcassidy2000/math/blob/590b06a750c2d39ca2f674f5f8818498b0cbebf2/research/rule30-all-dyadic-offset-early-ledger-rim-inversion.md) on the **same** W uses (1+z+z²)^k instead, so the two formal readouts obey the change of clock

    F₁₅₀(t) = (1+t)^−1 F₉₀(t/(1+t)).

This also follows directly by the binomial expansion of (1+z+z²)^k. The two readouts retain the same folded state; neither is the full stationary trace.

For each fixed k the first k+1 packet coefficients stabilize when the dyadic cut M≥2^k and M>k. In the moving left frame, bit j updates by l_(j−2) XOR (l_(j−1) OR l_j). Once the lower prefix is periodic with period dividing 2^(j−1), one period acts on the new bit by a map of a two-element set. After at most one such block the bit is periodic, with period dividing 2^j. Induction bounds the transient by 2^j−1. On the moving right the corresponding update is r_j XOR (r_(j−1) OR r_(j−2)), so the same bound on period holds without a transient. All dyadic M≥2^k consequently give the same first k+1 folded rim bits. The result exactly describes the early term at shared absolute times; it does not control the interfering sources at times s≥M or exclude a period for the actual center.

## Replay

The check sums the actual marked sources directly, without using telescoping, over 6048 common-time packets and 22176 quiet-interval ticks.

```js

function pulse(n,x){if((n+x)&1)return 0;const k=(n+x)/2;return k>=0&&k<=n&&((k&n)===k)?1:0;}
const N=64,U=[],E=[];let a=1n;
for(let s=0;s<=N;s++){
  U.push(a);let b=a&~(a>>1n),q=[];
  for(let j=0;j<=2*s;j++)if((b>>BigInt(j))&1n)q.push(j-s);
  E.push(q);a=(a<<2n)^(a<<1n|a);
}
let cases=0, checks=0;
for(const P of [64,128,256])for(let M=2;M<=N;M++){
 const rim=j=>Number(((U[M]>>BigInt(j))^(U[M]>>BigInt(2*M-j)))&1n);
 const real=T=>{let b=0;for(let s=0;s<M;s++)for(const x of E[s])b^=pulse(T-1-s,x);return b;};
 for(let t=P+M;t<=2*P;t++)if(real(t))throw Error(["quiet",P,M,t]);else checks++;
 for(let k=1;k<M;k++){
  const q=M-k;let b=0,c=0;
  for(let j=1;j<=k;j++)if(!((k-j)&1)){
   if(((((k-j)/2)&(q-1))===0))b^=rim(j);
   if((((k-j)/2)&k)===(k-j)/2)c^=rim(j);
  }
  const z=real(2*P+k);
  if(z!==b||(!(M&(M-1))&&z!==c))throw Error(["packet",P,M,k,z,b,c]);
  cases++;
 }
 if(real(2*P+1)!==(1^(M&1)))throw Error(["first",P,M]);
 if(real(2*P+2)!==(M&1))throw Error(["second",P,M]);
}
console.log({cases,checks});
```
