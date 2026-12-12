# Rule 30 seam parity survives at the independent rate up to nearly log₂ m updates

On a dyadic ring of m seam bits sampled uniformly among odd words, the fraction staying odd through t Rule 30 updates is 2^(-t)(1+o(1)) uniformly for
\[
 t\le \log_2 m-2\log_2\log_2 m-2.
\]
In particular every range t≤(1−ε)log₂ m is allowed. This improves [Ramanujan's half-logarithmic window](https://github.com/eliottcassidy2000/math/blob/e3112b5100c916ef5f21993dbe0f56e0e7b7abef/05-knowledge/results/ramanujan_rule30_tetrahedral_clock_multistep_survival_20261212.md). The improvement comes from the exact activation probability for the mixed derivative at the two extremal sites, not an independence assumption in time.

## Extremal pair activation

Write f_s for the time-s bit at the origin, expressed in the initial window [−s,s]. Its leftmost variable appears only as an isolated linear term (by left permutativity), so every nonlinear term has span at most 2s−1. The mixed Boolean derivative in the variables u=x_(−s+1) and v=x_s satisfies
\[
 \partial_u\partial_v f_s = \partial_v R_{s-1},
\]
where R_(s−1) is the right predecessor of the time-s bit. Indeed f_s=L+C+R+CR; only CR depends on both variables, C is left-permutive in u and independent of v, and R is independent of u. This identity is one of functions after fixing the other variables.

The right-end derivative of a time-h bit is a product of h factors 1+C_j along its rightmost ancestry, where C_j is the time-(h−1−j) predecessor at spatial position j, for 0≤j<h. Their leftmost input coordinates are 2j−h+1, strictly increasing. Each C_j is the corresponding leftmost fair bit plus a function of bits strictly to its right. Therefore the C_j are independent and fair: condition on all nonpivot coordinates and use the resulting triangular permutation. None uses the extremal derivative variable. The mixed derivative above is consequently 1 on exactly a 2^(−(s−1)) fraction of the other-bit assignments, including the empty product at s=1.

## Character bound by separated pairs

Let P_i be the cyclic weight parity at time i. For any nontrivial Fourier character of (P_0,...,P_t), let s≥1 be its highest time (s=0 is exactly balanced). Place floor(m/(4s)) endpoint pairs at spacing 4s, each with span 2s−1. No nonlinear term can contain selected sites from different pairs, including across the cyclic wrap. For each pair, lower-time polynomials cannot contain both selected sites. Among the translates of the time-s update, only one nonlinear window contains both, since the ring is at least 4s and its shorter oriented arc has exactly the maximal span. Thus the pair's conditional quadratic coefficient is exactly the mixed derivative above. Its supporting interval is inside the pair interval and disjoint from those of other pairs.

Condition on every variable except the selected endpoint bits. The character factors into two-bit signs (times a constant). When the pair coefficient is 1, the magnitude of its fair average is exactly 1/2: a quadratic Boolean function on two bits with nonzero xy term has three values of one sign and one of the other. When it is 0, bound the magnitude by one. The activation indicators are independent over the remaining intervals, so the original character is bounded in magnitude by
\[
 (1-2^{-s})^{\lfloor m/(4s)\rfloor}.
\]
Fourier inversion then gives relative survival error at most
\[
 (2^{t+1}-1)(1-2^{-t})^{\lfloor m/(4t)\rfloor}.
\]
If L=log₂ m and t≤L−2log₂ L−2, the negative log from the second factor is at least (1−o(1))L; that beats the at-most L log 2 contributed by the first factor. Rotation classes and words have the same ratio: every odd word on a dyadic ring has full period.

This is a finite random-input seam-clock result. It neither assumes exact independence of temporal parities nor reads the temporal center column of the isolated physical seed.

## Literal replay

All 174,762 fixed-complement assignments for s≤9 satisfy the mixed-derivative formula and the exact activation count.

```js
function replay(){
 function local(x,s){for(let h=s;h>=1;h--)x=(x^(x>>1|x>>2))&((1<<(2*h-1))-1);return x;}
 let windows=0;
 for(let s=1;s<=9;s++){
  const a=2,b=1<<(2*s),size=1<<(2*s+1);let nonzero=0;
  for(let x=0;x<size;x++)if(!(x&(a|b))){
   const d=local(x,s)^local(x|a,s)^local(x|b,s)^local(x|a|b,s);
   const right=local(x>>2,s-1)^local((x|b)>>2,s-1);
   if(d!==right)throw Error("mixed derivative");
   nonzero+=d;windows++;
  }
  if(nonzero!==2**s)throw Error("activation count");
 }
 return windows;
}
console.log(replay());
```
