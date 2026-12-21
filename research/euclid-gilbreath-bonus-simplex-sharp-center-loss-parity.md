# Exact parity threshold for losing the centered split

Use the [bonus-simplex adjacent comparator](https://github.com/eliottcassidy2000/abstract-structures/blob/bfdf6235ba6cb3366d16c765d0ff9fa98fe16f73/concepts/marked-path-jet-comparison/gilbreath-bonus-simplex-exact-single-turn.md). Write L=2b+ε, ε=0 or 1, and d for the simplex dimension. The objective is the last positive split before the unconstrained bonus forces full concentration, not the fixed-palette optimum.

**For every d≥11 and L≥8**, the centered split v=b is the unique last positive split precisely when
```
b < B(d,ε) = (ε+1)·2^d − floor((d+1)(d+4)/4 + ε(1+d/2)).
```
At and above B, the centered split is strictly suboptimal, with no center tie. For dimension 11 the even and odd half-width thresholds are 2003 and 4045 (full widths 4006 and 8091). Thus the logarithmic staircase has an exact parity-dependent correction, not just an asymptotic sign.

### The comparator can cross only once as width changes

Put T(n)=binom(n+d,d), c=d+ε+1, and
```
A(b)=(b+c) T(b+ε)/T(2b+ε).
F(b)=A(b)−(b+d)/T(b)−(ε+1).
```
The prior single-turn theorem says that F<0 means the middle wins uniquely, and F>0 means it loses. As a function of real b, A has at most one turn, a minimum. Indeed
```
(b+c) A'(b)/A(b) = 1 − Σ_(j=1)^d a_j(b+c)/((b+a_j)(2b+a_j)),  a_j=j+ε.
```
Each summand decreases strictly: (b+c)/(b+a_j) is nonincreasing and 1/(2b+a_j) strictly decreases. Also A(2)=(ε+3)(ε+4)/(d+ε+4)<ε+1 for d≥11. So to prove the threshold it suffices to show A(B−1)<ε+1 and F(B)>0. The two-map comparison then gives F<0 throughout [2,B−1] and F>0 for b≥B: after A rises past its value at 2 it is strictly increasing, and the subtracted (b+d)/T(b)=d!/product_(j<d)(b+j) decreases.

### Exact rounding

Let S1=Σ a_j, S2=Σ a_j², C=c+S1/2, so B=ceil((ε+1)2^d−C). Since C is a half integer, B−1+C is below the target (ε+1)2^d by at least 1/2. For b=B−1 or B and d≥16 one has b≥2^(d−1), c/b≤1/100, S1≤19d²/32, and c≤9d/8. Factor
```
2^d A(b)=(b+c) product_j (1+a_j/(2b+a_j)).
```
The upper bound by exp(S1/(2b)) gives
```
2^d A(b) − (b+C)
  ≤ [c S1/2 +(1+c/b)S1²/4]/b
  ≤ (0.335d³+0.09d⁴)/2^(d−1) < 0.23.
```
Here e^x≤1+x+x² for 0≤x≤1, valid for this exponent, and both degree ratios decrease for d≥16. At B−1 this proves the desired strict inequality.

At B, retain only the linear sum in the positive product and use a/(2b+a)≥a/(2b)−a²/(4b²). Since S2≤(d+1)S1≤cS1 and c/b≤1/100, this gives
```
2^d A(b) − (b+C) ≥ cS1/(8b).
```
The subtracted quantity 2^d(b+d)/T(b) is smaller: it is at most 2^d d^d/b^(d−1), and multiplying by b gives less than 1 via b≥2^(d−1) and d≤2^(d/2). Therefore F(B)>0 even when C is integral; the exact boundary is a win for the off-center split, not a tie.

Only dimensions 11 through 15 require the exact-integer endpoint checks:
```js
function T(b,d){let a=1n;for(let j=1n;j<=d;j++)a=a*(b+j)/j;return a;}
for(let d=11n;d<=15n;d++)for(let e of [0n,1n]){
 const c4=(d+1n)*(d+4n)+e*(4n+2n*d),B=((e+1n)<<d)-c4/4n;
 const a=b=>(b+e+d+1n)*T(b+e,d)-(e+1n)*T(2n*b+e,d);
 if(a(B-1n)>=0n||a(B)*T(B,d)<=(B+d)*T(2n*B+e,d))throw Error("endpoint");
}
```
This is an exact result about the finite bonus-simplex optimizer, not a prime-gap bound.
