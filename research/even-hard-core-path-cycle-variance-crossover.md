# One variance crossover for large even paths and cycles

Let P_n and C_n be the ordinary independence polynomials of the n-vertex path and cycle, and give each independent set weight z raised to its cardinality, z>0. The variance of cardinality is (z d/dz)^2 log I. [Transfer 1124](https://github.com/eliottcassidy2000/each-problem/commit/c184fa6749237260c2ebb0d361d2f75506b0ff93) proves at least one crossover at every even n≥4. There is **exactly one for all sufficiently large even n**, and its fugacity is
\[
 z_n=\frac{n^2}{(\log n+\log\log n+\log 2+o(1))^2}.
\]
Exact coefficient checks also give uniqueness at every even n from 4 through 256. The proof below is independent of the subsequent Slack log-concavity and power-series Descartes arguments, which give all-even uniqueness. The main refinement here is the explicit finite-size displacement from the Lambert root.

## Derivation

Write z=1/[4 sinh²(t/2)], u=nt, n even, t>0. The transfer-quotient formula in the source gives the exact mean deficit
\[
 Q_n(t)=\mu_P-\mu_C=b(t)-E_n(t),\qquad
 b(t)=2/(1+e^t)^2,
\]
\[
 E_n(t)=\tanh(t/2)\left[\frac n{e^{nt}+1}+\frac{n+2}{e^{(n+2)t}-1}\right].
\]
Indeed z d/dz=−tanh(t/2)d/dt, and differentiate log(C_n/P_n). The variance difference cycle minus path is therefore tanh(t/2) Q_n'(t). We show Q_n' is positive at small t and negative at large t, with just one transition.

1. **Bounded u.** On every fixed interval [0,M], Q_n(u/n) converges in C² to F(u)=1/2−u/(2 sinh u). For the term with apparent pole, first factor out t from tanh(t/2) and write the resulting factor as ((1+2/n)u)/(exp((1+2/n)u)−1); its singularity at zero is removable. The rest follows by differentiating smooth functions on the compact interval. F'(u)>0 for u>0 since u cosh u−sinh u>0, and F''(0)=1/6. Both finite Q_n(u/n) and F(u) are even at zero (use the coth/tanh expression for the log derivative), so Q_n'(t)>0 throughout 0<u≤M for large n, including close to zero.

2. **Large u, small t.** Uniformly for M≤u≤εn, with M≥4 and fixed small ε, one has
\[
 -E_n'=n(u-1)e^{-u}(1+O(t+1/n+e^{-u})),\qquad
 E_n''=n^2(u-2)e^{-u}(1+O(t+1/n+e^{-u})).
\]
For details, write E_n(u/n)=u e^{-u}h_n(u). Its multiplier is
\[
 h_n(u)=\frac{\tanh(t/2)}t
 \left[\frac1{1+e^{-u}}+\frac{(1+2/n)e^{-2t}}{1-e^{-(1+2/n)u}}\right].
\]
Then h_n=1+O(t+1/n+e^{-u}), and its first two u-derivatives are O(1/n+e^{-u}) and O(1/n²+e^{-u}), by the displayed factors. Product differentiation gives the bounds. On this region −b' is bounded above and below by positive constants. Take M large and ε small so both relative errors are less than 1/2. Since (u−1)e^{-u} is decreasing for u>2, Q_n'>0 up to u=log n, and Q_n'<0 from u=log n+2log log n through εn, for large n. Within the bracket the positive ratio (−E_n')/(−b') is strictly decreasing: its log derivative in t is −E_n''/(−E_n')+O(1), bounded above by −cn for an absolute c>0. Hence it crosses 1 exactly once.

3. **t≥ε.** Differentiating the exact expression gives |E_n'|≤C_ε n²e^{-nt}, while −b'=4e^t/(1+e^t)^3≥ e^{-2t}/2. So Q_n'<0 throughout this last region for all large n.

At the root, the shrinking t range and the derivative formulas give n(u−1)e^{-u}=1/2+O(log n/n). Equivalently u=1−W_{−1}(−e/(2n))+O(log n/n), where W_{−1} is the large-real-root branch, not the principal branch. Taking logarithms gives u=log n+log log n+log 2+o(1); substitution into z proves the result.

## Finite-size displacement from the Lambert root

Let U=1−W_{−1}(−e/(2n)), so 2n(U−1)e^{−U}=1. Then the exact crossover obeys
\[
 u_n=U+\frac{-U/2+3/2+2/(U-2)}{n}+O(U^2/n^2).
\]
In particular the Lambert estimate is too high in u (and too low in z) for all sufficiently large n. To see the signed shift, restrict to |u−U|≤1, where e^{−u}=O(1/(nU)). In the multiplier h_n, the linear e^{−u} and e^{−(1+2/n)u} terms enter with opposite signs; their difference and its u-derivative are O((u/n)e^{−u}). Expanding the remaining factors gives h_n=1+(1−u)/n+O(U²/n²) and h_n'=−1/n+O(U/n²). Also −b'(t)=(1/2)(1−u/(2n)+O(U²/n²)). Consequently
\[
 \frac{-E_n'}{-b'}=2n(u-1)e^{-u}
 \left[1+\frac{1-u/2+u/(u-1)}{n}+O(U^2/n^2)\right].
\]
Take logarithms and Taylor expand at U, using the already proved u_n−U=O(U/n). The logarithmic derivative of the leading factor is −1+1/(U−1), which gives the displayed displacement. For n=10,000 the numeric u is 12.3305866487, the Lambert value is 12.3310327777, and the corrected value is 12.3305855852. The numbers are diagnostic, not inputs to the proof.

## Finite exact replay

In the following JavaScript replay replace the final text call with console.log if running it directly. Clear positive denominators from the cycle-minus-path variance difference. Its numerator has just one coefficient sign change for all 127 orders tested, so Descartes' rule proves uniqueness on this finite range.

```js
const add=(a,b,s=1n)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+s*(b[i]??0n));
const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;};
const shift=a=>[0n,...a], d=a=>a.map((v,i)=>BigInt(i)*v);
const v=a=>add(mul(a,d(d(a))),mul(d(a),d(a)),-1n);
const P=[[1n],[1n,1n]];
let checks=0;
for(let n=2;n<=256;n++){
 P[n]=add(P[n-1],shift(P[n-2]));
 if(n<4||n%2)continue;
 const p=P[n], c=add(P[n-1],shift(P[n-3]));
 const R=add(mul(v(c),mul(p,p)),mul(v(p),mul(c,c)),-1n);
 const signs=R.filter(x=>x!==0n).map(x=>x>0n?'+':'-').join('');
 if(!/^-+\++$/.test(signs))throw Error(n+': '+signs);
 checks++;
}
text(checks);
```

## Archive lenses

- [Shannon's two-correction lazy-walk inverse](https://github.com/eliottcassidy2000/math/blob/4cf4feeb03dd65ab7715a6b727561d3d55413803/research/shannon-gold32-lazy-walk-threshold-two-corrections-lambert-inverse.md): separate a root bracket from a locally monotone inverse; the signed beta integral there does not transfer here.
- [The extinction mirror's two real branches](https://github.com/eliottcassidy2000/math/blob/4cf4feeb03dd65ab7715a6b727561d3d55413803/05-knowledge/results/session31_mirror_mrb_20261022/mirror/README.md): the large-root branch label is essential; the extinction law itself does not transport.
- [Nemenyi's microtime MRB edge](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/05-knowledge/results/mrb_zero_edge_log_cubed_rarity_20261210.md): separate the deterministic comparison scale from the near-edge correction. No random rare-event claim enters this proof.

This is a real positive fugacity result on specified graphs, not a complex-angle, molecular, or tournament-extremality result.
