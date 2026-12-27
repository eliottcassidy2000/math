# The ground-rung signed moment budget is exactly twice the degree

This sharpens the [finite-part moment bound](https://github.com/eliottcassidy2000/each-problem/commit/b3b8d83b99c3ed167536fdae251091feb2cd9980) at its endpoint n=1. Let L(t^k)=Γ(k−1/2)/(√π Γ(k)) at k≥1, with L(1)=0. For degree m≥1 the minimum total variation of a signed measure on [0,1] matching L is exactly 2m. Both the minimum measure and the maximizing bounded polynomial (up to sign) are unique.

Put θ_j=πj/m and t_j=sin²(θ_j/2). The unique minimizing measure is

    μ_m = −m δ_0 + Σ_{1≤j<2m, j odd} δ_(t_j)/(m t_j).

When two circle nodes project to the same point, their positive weights are added. The dual polynomial for −L is T_m(1−2t).

## Proof

Changing variables t=sin²(θ/2) in the finite-part integral gives L(cos kθ)=−2k: the integral of [sin(kθ/2)/sin(θ/2)]² from 0 to π is πk, by the finite geometric sum and orthogonality. The notation means the polynomial T_k(1−2t). Thus L on the even trigonometric polynomials of degree m is minus twice the Fourier multiplier |k|, evaluated at 0.

On the 2m-node grid this multiplier is read by weights w_j, the inverse discrete Fourier transform of the array |k| on frequencies −m+1,...,m. Here w_0=m/2. The cyclic second difference of the frequency array is +2 at frequency 0 and −2 at the Nyquist frequency m, zero elsewhere. Hence for j≠0,

    −4 sin²(θ_j/2) w_j = (1−(−1)^j)/m.

This yields the displayed measure. It has negative mass −m only at 0 and net mass zero, so its variation is 2m. The Chebyshev dual polynomial attains the opposite signs at every atom and gives the matching lower bound.

Every optimal measure must be supported on the m+1 Chebyshev extrema, since equality is required against the Chebyshev dual polynomial. Its weights there are unique by the Vandermonde matrix. Every optimal dual polynomial for −L takes the prescribed values at 0 and the folded odd nodes, and has derivative zero at every one of those nodes in (0,1). Counting the interpolation multiplicities gives m+1 conditions: one at 0, two per interior odd node, and one more at 1 when m is odd. They uniquely determine the polynomial. For degree zero the unperturbed cost is zero.

## Two scope checks

1. Adding Aδ_0 gives the exact norm 2m−A whenever A≤m, because the altered endpoint weight stays nonpositive and the same dual polynomial certifies it. Adding any fixed finite signed measure ν changes the norm by at most ||ν||, so the linear leading constant 2 survives any bounded signed bulk. This does not identify the O(1) term for general bulk.
2. The Chebyshev extremizer does **not** persist for 1<n<3/2, already at degree two. If −L_n were optimized by T_2(1−2t), a minimum measure would be supported on {0,1/2,1} and its atom at 1 would have to be nonpositive. Interpolation instead gives weight 2L_n(t²)−L_n(t)=(1−1/n)L_n(t)>0. Moreover L_n(T_2(1−2t))=f(n)−(4/n)L_n(t)<0, so the opposite sign cannot optimize −L_n either. The leading constant away from the ground rung is not claimed.

Numerical cross-check (the proof above is exact): all 2,144 moments through degrees 1 to 64.

```javascript
for(let m=1;m<=64;m++){
  let moment=0, scale=1;
  for(let k=0;k<=m;k++){
    if(k===1)moment=1;
    if(k>=2)moment*=(k-1.5)/(k-1);
    let observed=k===0?-m:0;
    for(let j=1;j<2*m;j+=2){
      const t=Math.sin(Math.PI*j/(2*m))**2;
      observed+=t**k/(m*t);
    }
    if(Math.abs(observed-moment)>2e-11*scale)throw Error([m,k,observed,moment]);
  }
}
```
