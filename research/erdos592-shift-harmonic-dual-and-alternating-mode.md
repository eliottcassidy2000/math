# An exact continuum limit for the harmonic shift-graph certificate

2026-12-12. Tightens [Erdős's multiscale finite dual for the shift graph](https://github.com/eliottcassidy2000/math/blob/b215852b8a220fc0b25b5a421788c80a6fcc5baa/05-knowledge/results/erdos592_fractional_slot_transversal_and_shift_certificate_erdos_20261212.md). The full shift graph has fractional chromatic number four; the new result gives a faster explicit finite certificate and the sharp leading constant for this **particular** distribution. It does not decide [#592](https://www.erdosproblems.com/592) or the palette for the entire Darby graph.

Give vertex (i,j), 1≤i<j≤n, weight 1/(j−i). Two vertices are adjacent when they are (i,j),(j,k), i<j<k. An independent family is contained in a directed cut (choose every used first endpoint on the first side; no used second endpoint can be there). Conversely all pairs from one side to the other form an independent family when ordered i<j. Let A_n be the largest independent weight fraction. Write W_n=nH_(n−1)−(n−1) for total weight. Then
```
A_n = 1/4 + (log 2)/(4 log n) + O((log n)^(-3/2)).
```
Moreover any maximizing cut alternates at all but O(n/√log n) neighboring pairs. Alternation need not be optimal at finite n. The even-n replay through n=16 explicitly exhibits this distinction. The finite fractional chromatic lower bound is 1/A_n, approaching four with O(1/log n) error rather than O(1/√log n) from the dyadic weights. No claim is made about the best possible finite dual or its rate.

## What a weighted cut reads

Let s_i=+1 on the first side and −1 on the second, and define
```
B(s) = Σ_(i<j) (s_i−s_j)/(j−i) = Σ_i s_i b_i,    b_i=H_(n−i)−H_(i−1);
Q(s) = Σ_(i<j) s_i s_j/(j−i).
```
The unnormalized cut weight is [W_n+B(s)−Q(s)]/4. The directed bias is a named boundary term B, and the correlation term Q is a symmetric Toeplitz energy. Elementary harmonic bounds give Σ_i |b_i|=O(n), Σ_i |b_i|²=O(n), and b is monotone with endpoints ±H_(n−1). For example for i≤n/2, |b_i|≤1+log(n/i) up to an absolute additive constant; summing the square is bounded by the integral of (1+log(1/t))² on (0,1].

With S(θ)=Σ_i s_i exp(i iθ) and normalized integration on [−π,π],
```
Q(s) = ∫ M(θ)|S(θ)|² dθ/(2π),
M(θ) = −log(2|sin(θ/2)|).
```
Indeed M has cosine coefficients 1/d, obtained by taking the real part of −log(1−r exp(iθ)) and sending r up to one. This limit holds in L¹, by the integrable logarithmic singularity. The integral of |S|² is n; M≥−log 2. In particular Q≥−n log 2.

An alternating s achieves Q=−n log 2+O(1), by the alternating harmonic sum, and has B=O(log n): pair adjacent terms of the monotone sequence b_i, with at most an endpoint left over. It obtains B−Q=n log 2+O(log n).

## Why the boundary cannot increase the leading coefficient

For a maximizing s, B−Q≥0 (even the average fair cut has zero excess), so Q≤B=O(n). The shifted multiplier M+log 2 is nonnegative and at least (log n)/2 throughout |θ|≤n^(−1/2). Hence the Fourier energy ∫_(low)|S|² is O(n/log n).

Let b̂ be the trigonometric polynomial with coefficients b_i. Parseval gives ∫|b̂|²=O(n). Also summation by parts and the monotone total variation bound give
```
|b̂(θ)| = O(log n / |1−exp(iθ)|),   θ≠0.
```
Consequently ∫_(high)|b̂|²=O(√n log² n). Split the Parseval pairing B=∫S overline(b̂) at n^(−1/2) and use Cauchy–Schwarz on each part. The low part is O(n/√log n), and the high part O(n^(3/4) log n), which is smaller asymptotically. Thus maximizing B is o(n) even though the raw boundary maximum is of order n. Together with Q≥−n log 2 and the alternating construction this proves the stated asymptotic, since W_n=n log n+O(n).

Finally at a maximizing s,
```
∫ (M+log 2)|S|² = Q+n log 2 = O(n/√log n).
```
The multiplier M+log 2 equals −(1/2)log(1−cos²(θ/2)) ≥ (1/2)cos²(θ/2). Parseval for (1+exp(iθ))S now bounds Σ_(i<n)(s_i+s_(i+1))² by O(n/√log n). Each nonalternating neighboring pair contributes exactly four, giving the stability assertion.

## Archive crosswalk

* [The lonely-runner Toeplitz PSD dual](https://github.com/eliottcassidy2000/math/blob/abf6e1c753e83056e4dd8c0d38008e949c63ec81/07-reflections/lrc14-toeplitz-psd-fourier-dual-codex-s157.md) suggested using the smallest Fourier multiplier rather than bounding each distance separately. Here the exact minimum is −log 2 at frequency π.
* [The positive Kakeya boundary transform](https://github.com/eliottcassidy2000/math/blob/abf6e1c753e83056e4dd8c0d38008e949c63ec81/01-canon/theorems/THM-2534-positive-kakeya-boundary-transform-and-crofton-reconstruction.md) separates directed drift from symmetric cut energy. Here that decomposition is exactly B versus Q, with the drift proved lower order for maximizers.
* [The cyclic Gilbreath–Fibonacci parity register](https://github.com/eliottcassidy2000/math/blob/abf6e1c753e83056e4dd8c0d38008e949c63ec81/research/gilbreath-cyclic-fibonacci-fiber-halving-register.md) suggested preserving an explicit alternating carrier rather than just a cut count. Here that carrier supplies the matching leading term and the spectral penalty detects every adjacent alternation defect; no claim about prime rows is involved.

## Exact replay

Each row is [n, maximum, alternating, total, number of maximizing cuts], in weights multiplied by lcm(1,…,n−1). All integers and intermediate scores here are exactly representable.

```js
const rows=[];
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let n=2;n<=16;n+=2){
 let L=1;for(let d=1;d<n;d++)L=L*d/gcd(L,d);
 const w=Array.from({length:n},(_,d)=>d?L/d:0);
 let total=0,best=-1,alt=0,ties=0;
 for(let d=1;d<n;d++)total+=(n-d)*w[d];
 for(let i=0;i<n;i+=2)for(let j=i+1;j<n;j+=2)alt+=w[j-i];
 for(let s=0;s<2**n;s++){
   let score=0;
   for(let i=0;i<n;i++)if((s>>i)&1)for(let j=i+1;j<n;j++)if(!((s>>j)&1))score+=w[j-i];
   if(score>best){best=score;ties=1;}else if(score===best)ties++;
 }
 if(best<alt || best*4<total)throw Error("score");
 rows.push([n,best,alt,total,ties]);
}
if(JSON.stringify(rows)!=="[[2,1,1,1,1],[4,14,14,26,2],[6,242,232,522,1],[8,2454,2328,5772,1],[10,19498,18472,48610,1],[12,269006,255256,699612,1],[14,4228930,4022880,11359222,1],[16,4992818,4751456,13726712,1]]")throw Error(JSON.stringify(rows));
console.log(rows);
```
