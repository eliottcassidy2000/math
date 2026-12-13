# The seam period 24 has no primitive 24th-root pole

Let c_w be the number of distinct costs on the slope-w band of the additive seam, letting rank be sufficiently large for each fixed w. This is a count of **values**, not named masks. [Riemann's closed formula](https://github.com/eliottcassidy2000/math/blob/32c122ace4330b82970c53d3d30eed19d9b92b3b/research/additive-seam-slope-band-closed-count-and-quasipolynomial.md) shows eventual quadratic quasipolynomial behavior of period 24. This note gives an exact ordinary generating function including the small slopes, proves 24 is minimal, and separates the two periods at the level of poles.

Put t=z³ and
```
A(t) = 1/(1−t) + 2t²/(1−t)³,
P(t) = 1+2t+2t²+t³+2t⁴+t⁵+t⁶+t⁷+t⁸.
```
Then
```
Σ_(w≥0)c_w z^w =
  (1+z⁴+z⁸) A(t)
  + z⁴ t(1−t⁴)/(1−t)²
  + z⁸ P(t)/(1−t)
  − t⁹(1−z⁸+z¹⁶)/[(1−t)²(1−z⁸)].
```
In particular, there is **no pole at a primitive 24th root**, even though no smaller quasipolynomial period works. The generating function has poles only at cube roots and eighth roots of unity. The two separate arithmetic mechanisms, not a primitive order-24 oscillation, give the period.

## Calculation

Write w=3a+4b with a≥0 and b=0,1,2; all other nonnegative w have no such representation and correspond to absent bands. In Riemann's formula,
```
c_w = a(a−1)+1 + B_b(a) − D(max(a−4b,0)).
```
Here D(h) is the sum of the within-bucket pair counts in a balanced eight-way split of h. Its first differences satisfy D(h+1)−D(h)=floor(h/8), so its generating function in h is t⁹/((1−t)²(1−t⁸)). The shifts by 4b and the weight z^(4b) give the factor 1+z¹⁶+z³². Divide by 1−t⁸=1−z²⁴ and cancel:
```
(1+z¹⁶+z³²)/(1−z²⁴) = (1−z⁸+z¹⁶)/(1−z⁸).
```
The other two functions B_b are encoded by their differences: for b=1 use the first four summands of t+t²+t³+t⁴; for b=2 the difference polynomial is exactly P. This proves the closed generating function without dropping the absent small slopes.

A primitive cube root is a double pole. Indeed the eventual coefficient of w is −(4(w mod 3)+1)/6, nonconstant of exact period 3, while the quadratic coefficient is constant. A primitive eighth root is a simple pole by direct substitution in the last term: its numerator there includes 1−1+1 and the other denominators do not vanish. Thus any eventual quasipolynomial period must be divisible by both 3 and 8. Equivalently, the linear coefficient detects the mod-3 part, and after subtracting that part a periodic correction has a unique zero residue modulo 8 before its constant normalization. Its least common period is 24.

## Integer coefficient replay

Expand the right-hand side by integer convolution and compare with the count formula for 401 slopes.

```js
const N=400,C=(n)=>n*(n-1)/2,g=Array(N+1).fill(0);
function add(shift,step,k,f){for(let i=0;shift+step*i<=N;i++)g[shift+step*i]+=k*f(i);}
for(let b=0;b<3;b++)add(4*b,3,1,a=>a*(a-1)+1);
for(let j=1;j<=4;j++)add(4+3*j,3,1,()=>1);
for(const [i,v] of [1,2,2,1,2,1,1,1,1].entries())add(8+3*i,3,v,()=>1);
for(const [i,v] of [[0,-1],[8,1],[16,-1]])for(let j=0;27+i+8*j<=N;j++)add(27+i+8*j,3,v,k=>k+1);
for(let w=0;w<=N;w++){
 const b=w%3,a=(w-4*b)/3,h=Math.max(0,a-4*b),l=Math.floor(h/8),r=h%8;
 const B=b===0?0:b===1?Math.min(a,4):a<=2?2*a+1:a===3?6:4+Math.min(a,8);
 const y=a<0?0:a*(a-1)+1+B-(8-r)*C(l)-r*C(l+1);
 if(g[w]!==y)throw Error([w,g[w],y]);
}
console.log("401 coefficient checks passed");
```
