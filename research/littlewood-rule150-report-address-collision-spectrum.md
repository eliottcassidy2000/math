# Two independent Rule 150 reports: the exact address-collision exponent

Two independent draws from the [last-born report measure](https://github.com/eliottcassidy2000/math/blob/ace7fc6ed58c33ca6a36b63ff7dcfc0a5200d1df/research/littlewood-rule150-report-renewal-and-dimension.md) land in the same depth-n dyadic address with probability C_n. It is asymptotic to a positive constant times s₀^(-n), with

    s₀ = λ² y₀ = 1.86098090567…,
    1 − 4y₀ − 12y₀² + 16y₀³ = 0,   0<y₀<1/4,   λ=1+√5.

The resulting collision dimension is log₂ s₀ = 0.89606325291… . It is smaller than the information dimension 0.93840284685…; the distinction is how heavily the calculation weights crowded addresses. Rule 90's full singleton population comparator instead has C_n=(5/9)^n exactly.

## Paired resets and the cubic

The exact renewal weights are p_k=[4·2^k−(−1)^k]/(3λ^(k+1)). If two addresses agree through n digits, either both start with n ones, or they share a complete first block 1^k0, after which both reset independently. Write t_n=Σ_(k≥n)p_k:

    C_0 = 1,
    C_n = t_n² + Σ_(k<n) p_k² C_(n−k−1),
    t_n = [4(2/λ)^n/(λ−2) − (−1/λ)^n/(λ+1)]/3.

Let P(s)=Σ_(k≥0)p_k² s^(k+1). With y=s/λ² its exact rational expression is

    P(s) = y/9 [16/(1−4y) − 8/(1+2y) + 1/(1−y)]
         = y(1+6y−8y²) / [(1−4y)(1+2y)(1−y)].

The generating function for C_n is (Σ_n t_n² s^n)/(1−P(s)). On the positive interval up to λ²/4 the function P increases from zero to infinity; its unique crossing of one is the cubic root specified above. All coefficients of P at positive degrees are strictly positive, so triangle inequality rules out a second zero of 1−P on |s|=s₀. The crossing is simple, and the strictly positive tail numerator converges at s₀. This yields the asymptotic with a strictly smaller exponential error term, and leading constant (Σ_n t_n² s₀^n)/(s₀ P'(s₀)). For Rule 90 both digits simply agree with probability (2/3)^2+(1/3)^2=5/9 independently at every address level. This compares population-weighted time draws, not unweighted times, prime signs, or a stationary Rule 30 column.

## Other orders

The same proof works for q identical-address draws, for integer q≥2, and for the partition sum Σ_I μ(I)^q for any real q>1. Replace each square in the renewal by power q. There is a unique positive crossing s_q of Σ_k p_k^q s_q^(k+1)=1 strictly before (λ/2)^q, and the exact dimension of the partition sum is log₂(s_q)/(q−1). The simple-root and competing-pole arguments use the same strictly positive coefficients, and work on a disk of radius (λ/2)^q. For integer q the crossing equation is rational: expand [4·2^k−(−1)^k]^q by the binomial theorem and sum each geometric series.

## Replay

Directly expands every cylinder at depths 1–17 (262,142 total), then compares the squared mass sum with the renewal recursion. The agreement checks are numerical; the formulas and the asymptotic pole argument are exact.

```js
const L=1+Math.sqrt(5);
const eq=y=>1-4*y-12*y*y+16*y*y*y;
let a=0,b=1/4; for(let j=0;j<60;j++){let y=(a+b)/2;if(eq(y)>0)a=y;else b=y;}
const root=a*L*L;
const p=k=>(4*2**k-(-1)**k)/(3*L**(k+1));
const tail=n=>4/(3*(L-2))*(2/L)**n-1/(3*(L+1))*(-1/L)**n;
const R=[1];
let rows=[[1,0,0]], checks=0;
for(let n=1;n<=17;n++){
  rows=rows.flatMap(([b,c,d])=>[[b+2*c+d,0,0],[d,b+2*c,b]]);
  let z=0;for(const [b,c,d] of rows)z+=((b+2*c/(L-2)+2*d/L)/L**n)**2;
  let r=tail(n)**2;for(let k=0;k<n;k++)r+=p(k)**2*R[n-1-k];
  R.push(r);if(Math.abs(z/r-1)>1e-11)throw Error(n);checks+=rows.length;
}
console.log({checks,root,D2:Math.log2(root),rule90:Math.log2(9/5),C17:R[17]});
```
