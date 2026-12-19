# A low jet controls stable entry for all integral polynomial starts

[Weil's two-graph decomposition](https://github.com/eliottcassidy2000/math/blob/13094b8fbbd43f5057e088f91e7b071fd9a1b19c/research/weil-chan-pak-half-linear-entry-analytic-polynomial.md) gives two bits of decay per wrapper. [The three-phase leading operator](https://github.com/eliottcassidy2000/math/blob/9cf8f18fefb721d2a5b63c35e61ad309c3dfa60d/research/heraclitus-chan-pak-polynomial-stable-entry-three-clock.md) and [Gauss's exact refinement](https://github.com/eliottcassidy2000/math/blob/42868e35d3804d392399923b2b7581d3a0e0b590/research/gauss-chan-pak-stable-entry-exact-third-phase.md) identify the two actual starts k and k³. The new observation is that the worst phase law extends to **arbitrary degree**, beyond [the finite 68-bit check](https://github.com/eliottcassidy2000/math/blob/89d5cde9b9257334400149c5a62adc1920b87b8a/research/chan-pak-dyadic-polynomial-state-transient-through-68.md).

For an integral polynomial f(k)=sum c_i k^i let X_f be the initial even nilpotent coordinate in the parity-branch graph splitting. Then as an identity of coefficient polynomials mod eight,

    X_f(x) ≡ c₀ + 2c₁x + 4[c₂x² − f'(1)x].

Consequences for evaluated stable-image precision after t wrappers:

1. If c₀ is odd, it is **exactly 2t** at every t.
2. If c₀ is even, it is at least 2t+1. Write λ=(c₀/2) mod 2 and μ=c₁ mod 2. For t≥1, it is **exactly** 2t+1 iff λ+μ·[t≠1 mod 3] is odd. Otherwise the leading evaluated contribution vanishes and there is at least one extra bit.
3. For **every odd polynomial**, entry precision is at least 2t+1+[t≡1 mod 3]. Every odd polynomial with odd linear coefficient attains that exact worst case for all precisions and all t, not just for the finitely checked range.

### Initial jet computation

As in Weil's notation e=f(2x), o=f(2x+1), y=o−Ge and X_f=e−Jy. The prior reduction gives G≡−D modulo four. Since e≡c₀+2c₁x modulo four, we have Ge≡−2c₁ modulo four. Thus

    y ≡ f(1)+2c₁+2x f'(1)  (mod 4).

Consequently Cy≡4x f'(1) mod eight. As E≡1 mod four and GCy≡0 mod four, U⁻¹y≡y mod four. Finally J≡C U⁻¹ mod eight because every later term contains factors four and two. Substituting gives the displayed jet.

### Propagate and evaluate

The reduced operator N/4 is Lg=x²g+xg'(x+1) mod two. Starting from the constant 1, the vector (g(1),g'(0),g'(1))=(1,0,0) is fixed. Starting from x it cycles as previously proved, with evaluation at x=1 equal to 0 only in phase one. For t≥1 evaluation at x=0 is zero for all inputs because of the factor x, and the companion odd branch G reduces to an adjacent difference. So the even branch decides whether the whole leading evaluated contribution is zero. Apply this to X_f mod two, or to X_f/2 mod two when c₀ is even, to obtain (1) and (2).

If f is odd, X_f/2≡(c₁−2 f'(1))x mod four. When c₁ is odd this is a unit multiple of the normalized starting coordinate for f=k, in the coefficient ring mod four; N/4 and the odd-branch graph are integral linear operators, so the mod-four evaluated pattern after any number of steps has exactly the same divisibility. Gauss's exact middle-phase bit then gives equality in (3). When c₁ is even, X_f is already coefficientwise divisible by four, so two bits per wrapper give the claimed uniform lower bound. No arithmetic classification at finer precision for this higher-valuation case is asserted.

The replay varies the low coefficients and verifies 576 independent raw-vector stable-image tests. It tests consequences rather than assuming the analytic splitting in the computation.

```js
function inStable(c,s,t){
 const M=1<<s,mask=M-1;
 let a=Array.from({length:M},(_,k)=>c.reduceRight((x,y)=>(k*x+y)&mask,0));
 const step=(a,q)=>a.map((x,k)=>(k*k*x+k*(a[(k+1)&mask]-a[(k-1)&mask])-q*x)&mask);
 for(let i=0;i<s;i++)a=step(a,1);
 for(let i=0;i<t;i++)a=step(a,0);
 return a.every(x=>x===0);
}
let checks=0;
for(let t=0;t<=3;t++)for(let c0=0;c0<4;c0++)for(let c1=0;c1<4;c1++)for(let c2=0;c2<=1;c2++)for(let c3=0;c3<=1;c3++){
 const f=[c0,c1,c2,c3],phase=t%3;
 if(c0&1){if(!inStable(f,2*t,t)||inStable(f,2*t+1,t))throw Error("constant");checks+=2;}
 else{
 const x=c0>>1,y=c1&1,nonzero=t===0?(x||y):(x^(phase===1?0:y));
 if(!inStable(f,2*t+1,t)||inStable(f,2*t+2,t)===!!nonzero)throw Error("two jets");checks+=2;
 if(c0===0&&c2===0){
  const s=2*t+1+Number(phase===1);
  if(!inStable(f,s,t)||((c1&1)&&inStable(f,s+1,t)))throw Error("odd polynomial");checks+=2;
 }
 }
}
console.log(checks);
```
