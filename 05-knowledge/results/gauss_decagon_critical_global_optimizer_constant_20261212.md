# Global optimizer and the critical shift constant for decagon mixing

[Euler's critical-line calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797076339291999) gives a log(m)/m shift in the symmetric subfamily. It is in fact the global optimizer over the entire sampling simplex, and the next constant comes from an explicit lazy-walk overlap. We use the conditional TV formula in the [seam-deficit model](https://github.com/eliottcassidy2000/math/commit/430e1127caa4da914d3f38401b4c71b966b1dcc3).

Suppose the equal bias magnitudes on two edges are b∈(0,1), the first bias is β=(1+b)/2, and there are m independent arms (m even for the decagon seam). Put s=sqrt(b). The optimal sampling probabilities have equal last two coordinates at every finite size m≥2. Write x_m for the first coordinate of any optimizer. Set

    x_c = 2s/(1+3s),
    λ(x) = b + (1−b)x,      η(x) = s + (β−s)x,
    L = λ(x_c)=η(x_c),       Δ = λ'−η' > 0,
    v = (1−x_c)s/L,          A = ((1+s)/(1−s))/sqrt(2πv),
    H = (L/Δ) log(A η'/λ').

Then the exact next term is

    x_m = x_c − (L/(2Δ)) log(m)/m + H/m + o(1/m).

Moreover, writing T_m for the best joint total variation from independent uniform deficit, and p=λ'/Δ, the minimum itself satisfies

    T_m = β^m − (Δ/(2λ')) A exp(η'H/L) L^m m^(−p/2) (1+o(1)).

All asymptotics hold for fixed b, not uniformly as b tends to 0 or 1.

## A finite symmetry theorem, not a symmetry ansatz

Given N₁=i, put j=N₂, k=N₃ and M=j+k. The absolute Fourier coefficients are

    C=b^M,   U=β^i b^k,   V=β^i b^j.

Conditional TV is max(max(C,U,V)/2,(C+U+V)/4). Both U+V and max(U,V) increase with |j−k| at fixed i. Given i, j is binomial with parameters (M,q), where q is the relative share of the second edge. The folded variable |2j−M| is stochastically smallest at q=1/2. In detail, the derivative of P(a≤j≤M−a) is M times the difference of the Bin(M−1,q) masses at a−1 and M−a; these are complementary indices, and the derivative is nonpositive for q≥1/2. Reflect for q≤1/2. At i=0 and m≥2 the TV expression is strictly increasing across nontrivial folded levels (the competing fixed coefficient b^m is no bigger than max(U,V)). Since i=0 has positive probability for x<1, unequal shares give strictly larger TV. At x=1 both other shares are zero. Thus Euler's symmetric localization applies globally, rather than just supplying a feasible upper bound.

## Refining the overlap to the minimizer constant

For equal sampling of the last two edges, E[U]=E[V]=β^m and E[C]=λ(x)^m. Pointwise, if B=max(U,V),

    0 ≤ B+C−2TV ≤ min(B,C).

The expectation of the upper bound is exponentially smaller than L^m in a fixed neighborhood of x_c. To establish this, tilt the multinomial law by C. At x_c the mean of log(U/C) per arm has the sign of

    2s log β − (1+s)s² log s < 0.

The inequalities −2log β>1−b and −s log s<1−s imply the strict sign. The same holds for V. Consequently some fixed small t>0 gives E[C^(1−t)U^t] and E[C^(1−t)V^t] with exponential base strictly below λ(x) uniformly near x_c. Shrink the neighborhood so the bases are below L. This bounds E[min(B,C)]. Using B=U+V−min(U,V) gives the two-term correction.

The remaining overlap is exactly η(x)^m E[s^|D|] where D is the sum of m lazy symmetric unit steps, with nonzero step probability v(x)=(1−x)s/η(x). Its expectation has the integral representation

    E[s^|D|] = (1/2π) ∫_(−π)^π [(1−s²)/(1−2s cosθ+s²)]
                                (1−v(x)+v(x) cosθ)^m dθ.

This follows from the Fourier series of s^|k|. Uniformly for x in a small compact neighborhood of x_c, v(x) stays strictly between zero and one. Away from θ=0 the characteristic factor has magnitude uniformly below one; at zero its expansion is 1−v(x)θ²/2+O(θ⁴). Gaussian scaling in the integral gives E[s^|D|] = ((1+s)/(1−s)) /sqrt(2π m v(x)) ·(1+o(1)) uniformly.

Use Euler's symmetric localization x_m=x_c−(L/(2Δ))log(m)/m+O(1/m). Put h=m(x−x_c)+(L/(2Δ))log m. On every compact h-window, Taylor expansion now gives the uniform objective limit

    (TV−β^m)/(L^m m^(−p/2)) → (exp(λ'h/L) − A exp(η'h/L))/2.

Its unique minimum is H: the two exponentials have positive slopes λ'>η'>0 and the derivative changes sign once. Euler's O(1/m) localization makes h_m bounded, so uniform convergence and uniqueness force h_m→H. Evaluating there gives the minimum formula. This last step avoids differentiating a discrete tail approximation.

## Replay

Exact rational arithmetic checks 9,072 finite symmetry comparisons for four bias pairs through m=14; the numerical lazy-walk recursion is a separate prefactor control, not the proof.

```js
const choose=(n,k)=>{let v=1n; for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;};
const max=(a,b)=>a>b?a:b;
function cost(m,p,b,beta){
 let num=0n;
 for(let i=0;i<=m;i++)for(let j=0;j<=m-i;j++){
  const k=m-i-j, I=BigInt(i),J=BigInt(j),K=BigInt(k);
  // Bias numerators share a known denominator of 32; each coefficient has m slots.
  const A=b**(J+K)*32n**I, B=beta**I*b**K*32n**J, C=beta**I*b**J*32n**K;
  const D=max(2n*max(A,max(B,C)),A+B+C);
  num+=choose(m,i)*choose(m-i,j)*p[0]**I*p[1]**J*p[2]**K*D;
 }
 return num;
}
let checks=0;
for(const [b,beta] of [[8n,20n],[2n,17n],[18n,25n],[28n,30n]])
 for(let m=2;m<=14;m+=2)for(let x=0;x<24;x++)for(let y=0;y<=24-x;y++){
  const base=cost(m,[BigInt(2*x),BigInt(24-x),BigInt(24-x)],b,beta);
  const test=cost(m,[BigInt(2*x),BigInt(2*y),BigInt(2*(24-x-y))],b,beta);
  if((2*y===24-x&&test!==base)||(2*y!==24-x&&test<=base))throw Error('symmetry');
  checks++;
 }
console.log({integerSymmetryComparisons:checks});
for(const s of [1/4,1/2,3/4]){
 const beta=(1+s*s)/2, xc=2*s/(1+3*s), ep=beta-s, lp=1-s*s, L=s*s+lp*xc;
 const v=(1-xc)*s/L, A=(1+s)/(1-s)/Math.sqrt(2*Math.PI*v);
 const h=L/(lp-ep)*Math.log(A*ep/lp);
 const m=5000, old=Float64Array.from({length:2*m+1},(_,i)=>+(i===m));
 let z=old, w=new Float64Array(z.length);
 for(let i=1;i<=m;i++){
  for(let k=m-i;k<=m+i;k++)w[k]=(1-v)*z[k]+v/2*((z[k-1]||0)+(z[k+1]||0));
  [z,w]=[w,z];
 }
 const a=Math.sqrt(m)*z.reduce((t,p,j)=>t+p*s**Math.abs(j-m),0);
 console.log({s,xc,shiftConstant:h,scaledOverlap:a,limit:A});
 if(Math.abs(a/A-1)>.01)throw Error('overlap prefactor');
}
```
