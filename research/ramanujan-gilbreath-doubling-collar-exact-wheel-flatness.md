# Exact wheel flatness for doubling-collar safety bands

The [ruler calculation](https://github.com/eliottcassidy2000/math/blob/df9b61f0ff8fa1e24527cbb4613707a7fb35c276/research/gilbreath-doubling-collar-binary-ruler-and-height-law.md) and [odd-wheel mixing](https://github.com/eliottcassidy2000/math/blob/4b716c66c3786aebb8bdbd7537448b2cd854dca7/research/gilbreath-doubling-collar-odd-wheel-fourier-mixing.md) leave a finite question: which wheels are **exactly** balanced, rather than only asymptotically mixed?

In width w at height cap 0≤h≤w−2, retain the complete bands, including the h inputs past S=2^w−w−1. Let n=w−h−2 and L=2^(h+2)−3. Then:
- On an **odd** wheel m, the safe-input histogram is exactly flat if and only if m divides L. For example, cap one is exactly flat mod 5 at every width admitting that cap, but not mod 3 or mod 15.
- On an **even** wheel m, compare within each parity class, allowing the two parity masses to differ. The histogram is exactly flat within both classes precisely at m=2, or at m=4 with n≥1. In particular no mixed wheel with a nontrivial odd part is exactly flat within parity, even if its odd part divides L.
- At any fixed even m, as w grows with h fixed the within-parity histograms do mix. For a uniform input in [0,S] conditioned on x≡r mod m, the cap-h probability differs by o(1) from (L+σ)/2^(h+2), where σ=+1 iff r has the center parity w−h−1. Thus cap one alternates between 3/4 and 1/2 according to parity rather than converging to the odd-wheel value 5/8. The clipped histogram is not covered by the exact flatness assertions.

## Proof

A uniformly sampled safe input in the complete bands can be written as a+2 Σ b_j A_j+U, where a=2^(h+1)+w−h−3, A_j=2^(h+1+j)−1 is odd, the n bits b_j are independent fair, and U is independent uniform on the L consecutive offsets around zero. At a root ζ of exact order d, the transform is a phase times
```
  (1+ζ+...+ζ^(L−1))/L · Π_j (1+ζ^(2 A_j))/2 .
```
For odd d>1 no bit factor vanishes; the interval vanishes exactly when d divides L. This gives the first equivalence, including necessity at a primitive root. For even m with nontrivial odd part q, test a root of order 2q. The interval length is odd, and ζ^(2 A_j) has odd order, so there is no zero. This character is neither trivial nor the parity character. For m=2^v with v≥3, use a primitive root: ζ^(2 A_j) has order 2^(v−1)≥4, again precluding zero. For m=4 its two nonparity characters have ζ^(2 A_j)=−1, so one free bit suffices and no free bit fails. Mod 2 is vacuous.

For fixed even m, each nontrivial character of the normalized center Σ b_j A_j has order d>1 dividing m/2. If d divided two consecutive A_j, it would divide A_(j+1)−2A_j=1. Thus each pair of bits supplies an absolute Fourier factor at most cos(π/d)<1 (or zero at d=2). The centers mix within their parity coset; the offsets have even radius and hence give (L+1)/2 inputs in the center parity and (L−1)/2 in the other parity per band, before clipping. Removing h points changes any residue count by at most h. Dividing the resulting counts by 2^w/m+O(w+1) proves the asserted cap probability at fixed h,m.

## Transfer and limits

The [October Collatz certificate archive](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/algorithmic_collatz_measure_20261005.md) keeps fair binary cylinders distinct from weighted mass on named positive integers. Its source, [Reimann §2.1, Kraft’s on-cylinder counting argument](https://arxiv.org/html/2408.05121v1#S2.SS1), supplies the same fair-bit bookkeeping, not the Fourier conclusion. Here the separate interval convolution can create exact zeros absent in the cylinder law, and parity groups can preserve a mode even when an odd projection has erased it. An odd wheel hit does not select the actual next prime, and none of these frozen model statements addresses the prime-2 boundary.

## Exact replay

```js
let trials=0;
for(let w=2;w<=12;w++)for(let h=0;h<=w-2;h++){
 const n=w-h-2,S=2**w-w-1,L=2**(h+2)-3;
 const C=Array.from({length:w},(_,j)=>2**j-1), good=[];
 for(let x=0;x<=S+h;x++)
   if(C.reduceRight((u,c)=>Math.abs(u-c),x)<=h)good.push(x);
 for(let m=1;m<=80;m++){
  const H=Array(m).fill(0);
  for(const x of good)H[x%m]++;
  const eq=m%2?H.every(a=>a===H[0]):H.every((a,j)=>a===H[j%2]);
  const predicted=m%2?L%m===0:m===2||(m===4&&n>0);
  if(eq!==predicted)throw [w,h,m,eq,predicted];
  trials++;
 }
}
if(trials!==5280)throw trials;
```
