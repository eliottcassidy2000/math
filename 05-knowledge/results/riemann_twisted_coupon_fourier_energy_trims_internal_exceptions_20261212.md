# Fourier energy trims internally exceptional coupon orbits

2026-12-12. At the central coupon crossover, the remaining **internal** exceptions can be reduced to two types: near self-alignments or a large antiperiodic Fourier atom. This complements [the generic tuple expansion](https://github.com/eliottcassidy2000/math/commit/35050526c7b2b9957f2e707d06b65ac038f932b7), [the short-core propagation obstruction](riemann_twisted_coupon_short_core_full_class_nontightness_20261212.md), and [the common repair of small short-period halos](https://github.com/eliottcassidy2000/math/commit/d1b342478e901a57dcbd539e78be7276d98fc519).

Use the signed shift T on m signs, the usual bank center B=(log N_m+x)/(2mv), and v=P(S_m>=A)~κ/m² with A=m−2r and x bounded. For a full orbit represented by a sign word z, put

    R_s = m^(-1)<z,T^s z>,  0<=s<m,
    rho = max_(1<=s<m) |R_s|,     E = ∑_(s=0)^(m−1) R_s².

Take 0<δ<1 fixed and any fixed 0<β<2δ/(2−δ). In either the fixed-size or Poissonized bank, with probability tending to one, **no missed full orbit** has all three properties

    rho > (log m)^(-2),     rho <= 1−δ,     E <= m^β.

The first condition means this is a result about atypical orbits excluded from the internally generic bank, not another calculation on generic tuples. The statement is uniform in clock length. In the antiperiodic Fourier basis let p_j=|<z,f_j>|²/m, so ∑p_j=1. Since E=m∑p_j², it follows that with high probability every internally atypical miss either has rho>1−δ or has a Fourier atom p_j>m^(β−1). This does not assert that either of these remaining types necessarily produces a miss.

## Two-cap cost counted by shifts

For any two nonantipodal centers with normalized correlation σ, decompose their scores as U+V and U−V: U is the sum of the (1+σ)m/2 agreement signs. A double hit requires U>=A+|V|, hence its probability is at most

    exp(−A²/[m(1+σ)]) <= m^(-4/(1+|σ|)+o(1)).

Here A²/m~4 log m by the binomial moderate-deviation estimate, and the error is uniform over any fixed range bounded away from |σ|=1. Antipodes never double hit. For any given phase of the orbit, the other phases have correlations corresponding to the signed shifts R_s and −R_s; no counting of arbitrary center pairs is needed. Split at a fixed t=1/16. There are at most 2 E/t² phases with |correlation|>t, apart from self/opposite phases; all their |correlations| are <=1−δ. Bonferroni and the phase counting give a lower bound for the orbit hit mass u:

    u >= 2mv − O(m² m^(-4/(1+t)+o(1)))
               − O(m E m^(-4/(2−δ)+o(1))).

The subtracted weighted cost at bank size B=Θ(m²) is bounded by

    m^(4−4/(1+t)+o(1)) + m^(3+β−4/(2−δ)+o(1)).

Both exponents are strictly below 1, so the miss probability of every orbit with the two latter conditions is bounded by N_m^(-1) exp(O(m^(1−ε))) for some ε>0 depending on δ,β. In both bank models one may use the elementary exponential void upper bound exp(−Bu), with rounding harmless.

There are at most N_m exp(−c m/log⁴m) full classes violating internal genericity. For each s from 1 to m−1, R_s on uniform signs has mean zero and changing one sign affects at most two summands; bounded differences and a union over shifts give the stated bound on words. Every full class has 2m representatives and the exceptional condition is invariant, while the fraction of nonfull words is exponentially small by the proper half-period bound. Multiplying the class count by the uniform miss bound proves the claim, with error exp(−Ω(m/log⁴m)) for fixed δ,β. This is a first-moment trim, not a uniform replacement of the distinct cross-tuple estimates.

## Fourier dictionary and a genuine nongeneric family

The signed shift has eigenvalues exp(πi(2j+1)/m), 0<=j<m. With the orthonormal Fourier eigenvectors f_j, the spectral expansion is R_s=∑p_j exp(πi(2j+1)s/m). Their frequency differences are ordinary m-th roots; therefore orthogonality over s=0,...,m−1 gives E=m∑p_j². Phases at s and s+m are opposites, so there is no second copy of E in the one-sheet Fourier formula.

For an example the condition genuinely adds, at even m take independent fair signs b_i, and duplicate each one in successive positions (b_0,b_0,b_1,b_1,...). The expected shift-one correlation is 1/2 and the expected shift-(m−1) correlation is −1/2; all other nontrivial shifts have mean zero, because they couple distinct blocks. Changing a block changes at most four correlation summands. Thus all shifts within O(log m/√m) of their means simultaneously with probability tending to one, giving rho=1/2+o(1) and E=O(log²m). These words have full orbit once rho<1; a shorter period would make a nontrivial signed shift fix or negate the word. Consequently there are exponentially many such classes, all covered with high probability despite failing the internal genericity test by a fixed amount.

## Checks and connections

The numerical Parseval replay checks all 1,020 sign words at lengths two through nine, with maximum error below 1.3e−14. The asymptotic bounds above do not rely on numerical checks.

- [Rule 30 clock-fibre Fourier shells](https://github.com/eliottcassidy2000/math/commit/9226310f8df834fb60e009e33bcc09cfe5f425c9) suggested keeping Fourier energy and geometric separation as distinct hypotheses, rather than using either as a proxy for the other.
- [Lonely Runner signed cut and resonance correction](https://github.com/eliottcassidy2000/math/commit/e2a6750d4bec0c5a619120e936a5dd074db1d1b5) suggested controlling the aggregate interaction by splitting into common weak terms and sparse strong resonances.
- [Collatz exponent streams on one 2-adic tape](https://github.com/eliottcassidy2000/math/commit/9dc16269ce6c9b19c300e09102554db540e840ba) provides an analogy for counting alignment classes before estimating coupling. The actual signs here are an antiperiodic Euclidean Fourier calculation, not a 2-adic stopping law.

```js
function checkAntiperiodicEnergy() {
  let count=0, error=0;
  for(let m=2;m<=9;++m) for(let x=0;x<(1<<m);++x){
    const a=Array.from({length:m},(_,i)=>1-2*((x>>i)&1));
    const R=Array.from({length:m},(_,s)=>a.reduce((t,u,i)=>t+u*a[(i+s)%m]*(i+s<m?1:-1),0)/m);
    const p=Array.from({length:m},(_,j)=>{
      const z=(2*j+1)*Math.PI/m;
      const X=a.reduce((t,u,i)=>t+u*Math.cos(i*z),0);
      const Y=a.reduce((t,u,i)=>t+u*Math.sin(i*z),0);
      return (X*X+Y*Y)/(m*m);
    });
    const e=Math.abs(R.reduce((t,u)=>t+u*u,0)-m*p.reduce((t,u)=>t+u*u,0));
    error=Math.max(error,e); if(e>1e-10)throw Error("Parseval");++count;
  }
  return [count,error];
}
console.log(checkAntiperiodicEnergy());
```
