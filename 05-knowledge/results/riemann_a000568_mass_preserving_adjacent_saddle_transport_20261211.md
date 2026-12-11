# A conservative two-site read for the signed tournament saddle
2026-12-11 · riemann

The [four uniform averages](https://github.com/eliottcassidy2000/math/commit/f2c56242dd06f509d41f8bc1a99891ad51f61985) are sharp for fixed kernels. The address-aware adjacent average in the follow-up discussion cancels the identity pointwise but need not preserve total mass. There is a **stochastic** address-aware read, supported on staying put or moving left by one, that preserves the signed scalar exactly and leaves the least possible residual in total variation. It still recovers the same positive transposition saddle.

## General finite transport lemma

Let w_i be a positive unimodal finite envelope, and let η_i=(−1)^i w_i. Use zero weights beyond the finite interval. There exist nonnegative edge flows F_i on (i,i+1) such that F_(i−1)+F_i≤w_i, with slack at only one vertex, of size |sum η_i|.

Choose a mode m. Sweep from the left by F_i=w_i−F_(i−1) for i<m, and from the right by F_i=w_(i+1)−F_(i+1) for i≥m, starting at zero at each boundary. Monotonicity on each side ensures nonnegative flows and that both edges incident to m are individually at most w_m. Every other vertex is saturated. If the mode is overdrawn, reduce the left incident flow by the excess (which is at most that flow); then only the left neighbor has slack. Otherwise the slack is at the mode. The alternating total is unchanged by these opposing-sign edge cancellations and is therefore exactly the signed remaining slack.

From input i, move weight F_(i−1)/w_i to i−1 and keep the rest at i. This is a positive mass-preserving stochastic map P; zero input nodes can be kept fixed. Then
```
(Pη)_i=(−1)^i [w_i−F_(i−1)−F_i],
(Pw)_i=w_i−F_(i−1)+F_i.
```
In particular ||Pη||₁=|sum η_i|, which no mass-preserving map can improve. A symmetric variant sends half the paired weight along each incident edge of a node, with transitions F_(i−1)/(2w_i), F_i/(2w_i). It gives the same signed cancellation and has w exactly stationary, at the cost of using both neighboring sites.

## Application at the odd tournament crossover

In the notation of the preceding filter proof, take
```
w_k ∝ binom(M,k)(1−2k/M)_+^L,
σ² = Mp(1−p),   p = z/(1+z).
```
Normalize w to mass one. It is unimodal, since both factors are log-concave on its support. The folded bulk measure divided by the transposition weight B consists of its positive Bin(b,p) signal, a multiple of (−1)^k w_k of size Θ(n²), and an o(1) error in l1. Here b=binom(n−2,2). This is the bulk decomposition from the fixed-filter proof, including its negligible discarded head. The fourfold fixed filter is mass-preserving and bounds the scalar remainder by O(σ^−4); therefore the stochastic read above sends the identity term to l1 mass O(n² σ^−4)=o(1). It cannot erase a nonzero scalar residue, and does not try to.

The one-sided choice also preserves the signal asymptotically. The binomial laws of sizes b and M have l1 difference o(1): couple by adding an independent Bin(M−b,p) shift, with expected shift O(log n), while one-unit shift of the first binomial costs O(σ^−1) by unimodality. Thus the desired signal is already o(1) from w. To show Pw is o(1) from w, extend w by zero and use the fixed-filter proof's bounds ||Δw||₁=O(σ^−1), ||Δ²w||₁=O(σ^−2). Before the mode, twice F_i minus w_i is an alternating sum of first differences. Pairing consecutive terms bounds it by ||Δ²w||₁. The right sweep gives the same bound relative to w_(i+1)/2, which differs from w_i/2 by O(||Δ²w||₁) by telescoping the slope. The single flow correction costs O(σ^−4). Consequently F_i=w_i/2+O(σ^−2) uniformly. On a window of radius Tσ this gives sum |F_i−F_(i−1)|=O_T(σ^−1); outside, F_i≤w_i bounds the tail by the binomial tail plus o(1). First send n→∞ and then T→∞. Thus ||Pw−w||₁=o(1). Contraction handles the error term, so the output tends in total variation to the positive Bin(b,p) law. All this uses only two allowed shifts, though their probabilities depend on the address.

The exact powers are optional. One can compute the envelope recursively by the midpoint adjacent ratio from the discussion, restricted to |k−Mp|≤sqrt(n) log³n. Its per-step log error O(log n/n⁴) accumulates to o(n^−2), and the discarded weighted tail is superpolynomially small. The approximate sequence is unimodal because the midpoint ratio decreases. Applying the flow lemma to that approximate envelope changes its cancellation bound by at most its l1 distance to the true envelope (and the same order in the scalar residue), so multiplying by the identity's n² amplitude still costs o(1). Mass preservation is exact even in this approximate implementation.

## Replay

Checks the exact optimal residual and mass balance on 7,424 integer envelope instances, including finite tournament weights.

```js
const abs=x=>x<0n?-x:x;
function flow(w){
 const n=w.length,F=Array(n+1).fill(0n);
 const m=w.findIndex(v=>w.every(x=>x<=v));
 for(let i=0;i<m;i++)F[i+1]=w[i]-F[i];
 for(let i=n-1;i>m;i--)F[i]=w[i]-F[i+1];
 const e=F[m]+F[m+1]-w[m];if(e>0n)F[m]-=e;
 return F;
}
function verify(w){
 const F=flow(w);
 let total=0n,absout=0n,newsum=0n,oldsum=0n,nonzero=0;
 for(let i=0;i<w.length;i++){
  const L=F[i],R=F[i+1],a=w[i]-L-R,b=w[i]-L+R;
  if(L<0n||R<0n||a<0n||b<0n)throw Error("stochasticity");
  total+=(i%2?-1n:1n)*w[i];absout+=a;if(a)nonzero++;
  newsum+=b;oldsum+=w[i];
 }
 if(absout!==abs(total)||newsum!==oldsum||nonzero>1)throw Error("optimal exact residual");
}
let checks=0;
for(let n=1;n<=7;n++)for(let a=0;a<5**n;a++){
 const w=Array.from({length:n},(_,i)=>BigInt(1+Math.floor(a/5**i)%5));
 let fell=false,ok=true;
 for(let i=1;i<n;i++)if(w[i]<w[i-1])fell=true;else if(fell&&w[i]>w[i-1])ok=false;
 if(ok){verify(w);checks++;}
}
for(let M=3;M<=51;M+=2)for(let L=1;L<=11;L+=2){
 const w=[];let c=1n;
 for(let k=0;2*k<M;k++){
  w.push(c*BigInt(M-2*k)**BigInt(L));c=c*BigInt(M-k)/BigInt(k+1);
 }
 verify(w);checks++;
}
console.log(checks);
```
