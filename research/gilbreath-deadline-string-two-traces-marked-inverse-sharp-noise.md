# Two traces plus one signed endpoint read recover the string, with a sharp square-root noise bound

For a string with interval length L>0 and masses a,b≥0 at its left and right endpoints, use the [zero-resolvent inverse theorem](https://github.com/eliottcassidy2000/math/blob/8c91bbc9870e2259108ddeb437811e14ce2ece8f/research/gilbreath-deadline-string-three-trace-inverse.md). It reconstructs the unordered string from three traces T₁,T₂,T₃ and uses a signed endpoint Green read only to orient it. **The signed read can replace T₃ entirely.** The first two traces and the signed endpoint read give the ordered string, with uniform inverse Hölder exponent 1/2 on every bounded parameter box with length bounded away from zero. Away from the massless corner the marked inverse is locally Lipschitz. Without the marked read, the optimal uniform exponent for the three traces is only **1/3**, including for the full unordered parameter list. These are conditioning statements for the synthetic deadline model, not for actual prime gaps.

## The marked scalar equation is monotone on the physical chart

Set A=T₁, B=(T₁²−T₂)/2, x=L², r=L/(L+a+b), q=ab/[L(L+a+b)]. For fixed A,B the known inverse gives

    r(x)=15/8−(15/2)A/x+45B/x²,
    q(x)=1/8−(3/2)A/x+15B/x².

The signed read is V=K(0,0)−K(L,L)=r(b−a). Hence it solves

    V²=Ψ(x):=x[(1−r(x))²−4r(x)q(x)].

At fixed A,B, differentiation gives x r'=(r−15q)/2 and x q'=(r−1−7q)/2. In particular

    Ψ'(x)=1−r+(15−7r)q+30q².

Any two physically admissible lengths for the same A,B lie in 0<x≤6A. Throughout the interval between them q≥0, since x²q/210 is the derivative of the three-trace cubic and is decreasing on that interval. Also r≤1 throughout: multiplying r−1 by x² gives an upward quadratic with nonpositive endpoint values. Thus Ψ strictly increases between admissible lengths, as its nonnegative derivative can vanish only at r=1,q=0, not on any interval. The marked equation therefore has at most one physical root. Recover a+b=L(1−r)/r and b−a=V/r to orient the two masses. This argument does not require T₃ or any frequency root-finding.

On a compact parameter box, uniqueness and continuity give uniform continuity of the inverse. Compare two nearby physical strings using the Ψ chart of the larger squared length x; if their data are ε apart, the Ψ difference between their squared lengths is O(ε), since chart coefficients are smooth on positive lengths. At points away from r=1,q=0 the derivative is bounded below locally, giving Lipschitz recovery. Near the massless corner, on this short backwards interval r' is uniformly positive, so 1−r(t)≥c(x−t). Also q stays nonnegative backwards there, because r≤1 and q'≤0 while q≥0 (at a putative zero the same inequality holds). Consequently Ψ(x)−Ψ(y)≥c(x−y)² for y≤x. This gives the uniform square-root estimate, then a+b and b−a are recovered smoothly from x,A,B,V. Sharpness holds at the massless corner: take L=1−s and a=b=s/2. At s=0 the first derivatives of A and B vanish because the partial derivatives in L and in a+b agree there; V=0 identically. The length and masses change at order s, while the data change at most at order s².

## Three unmarked traces: the cubic-root distortion is real

Use C=(T₁³−3T₁T₂+2T₃)/6 and F(t)=t³/5040−At²/280+Bt/14, so C=F(x). Fix the chart from the larger squared length x. At its physical root F'(x)=x²q/210≥0 and x≤6A. On the interval y≤t≤x,

    F'(t)≥F'(x)+(6A−x)(x−t)/840+(x−t)²/1680.

Thus the data error ε bounds a fixed positive multiple of (x−y)³+(a+b)(x−y)²+ab(x−y) on a bounded parameter box with L bounded below. This uses F''(t)=(t−6A)/840 and matters even when the other chart's root y is not admissible for A,B. It gives the uniform cube-root bound for length and, through its smooth formula, for the sum of masses.

For the individual unordered masses let S=a+b and P=ab in the larger-root chart. The discriminant S²−4P varies by O(ε+S·(x−y)+(x−y)²): the chart derivative of S is bounded, while that of P=xq/r is O(S) at x by the formula for q'. If S=O(ε^(1/3)), both masses in both strings already satisfy the desired bound. Otherwise the sums are comparable. If the larger-root discriminant is at least S²/2, divide the bound on its change by the sum of the two square roots, which is at least S/√2. If the discriminant is smaller, then P≥S²/8 and the linear term in the integrated cubic gives x−y=O(ε/S²); the discriminant change is O(ε/S), whose square root is O(ε^(1/3)). This proves the same optimal exponent for the unordered pair.

To see that a better uniform exponent is impossible, set A=1/6, B=(1−s²)/120 and use two squared lengths x=1−t s with t=11/10 and t=13/10. For either t, as s→0,

    S=t s/2+O(s²),    P=(t²−1)s²/8+O(s³),
    S²−4P=(2−t²)s²/4+O(s³).

Both strings therefore have positive masses and positive discriminant. They have identical A,B, length difference Θ(s), and C difference Θ(s³) (integrate the positive derivative, of order s² on the segment). Thus no uniform exponent above 1/3 survives even with physically admissible data.

## Small numerical check of the sharp family

```js
function check(e,t){
 const A=1/6,B=(1-e*e)/120,x=1-t*e;
 const r=15/8-7.5*A/x+45*B/(x*x),q=1/8-1.5*A/x+15*B/(x*x);
 if(!(r>0&&r<1&&q>0&&((1-r)**2)>4*r*q))throw Error([e,t,r,q]);
 const C=x**3/5040-A*x*x/280+B*x/14;
 return [Math.sqrt(x),C];
}
for(const e of [.01,.001,.0001]){
 const u=check(e,1.1),v=check(e,1.3);
 console.log([e,(u[0]-v[0])/e,(u[1]-v[1])/e**3]);
}
```

## Archive crosswalk

- [July Freiman near-progression stability](https://github.com/eliottcassidy2000/math/blob/4942d763aae28e4cb29315a8ee39d5650fe8a8cb/07-reflections/freiman-stability-via-longest-AP-monotonicity-opus-S222.md): an inverse statement has to price the distance to its exceptional configuration. Here the exceptional set is the massless corner and the two branches of the endpoint discriminant.
- [August polynomial-graph hidden double roots](https://github.com/eliottcassidy2000/math/blob/d7453ad6d5bbdcec636e8ea7772bda1a24988c88/01-canon/theorems/THM-3964-polynomial-graph-hidden-double-root-normalization.md): an algebraic collision needs a chosen normalization chart. Here positivity selects the monotone branch, and a signed marked read changes the worst singularity.
- [November Chan–Pak discriminant decoder](https://github.com/eliottcassidy2000/math/blob/a13180d984378ae72c217c09ee4acc53b21e7c79/05-knowledge/results/chanpak_graceful_ternary_20261115/DISCRIMINANT.md): a square-root test is exact only after choosing the physical branch. Here one marked Green value supplies both the quadratic discriminant after scale is recovered and its orientation.
