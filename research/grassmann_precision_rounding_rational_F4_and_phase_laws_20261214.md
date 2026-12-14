# The precision-rounding phase has exactly one rational field

The [refined Grassmann circuit transition](https://github.com/eliottcassidy2000/math/blob/f12b1868cd40ac075a0c0fd4a756482e68cdc8c3/research/grassmann_nonbinary_norm_transition_log_shift_and_rounding_20261214.md) gives an explicit real center J_m for the first negative comparison on the late alternating parity. The actual index is on the lattice k≡m (mod 2). This makes a further arithmetic distinction: **F₄ is the only field with a rational entropy slope.** For every other fixed field q>2 the winning lattice index overshoots J_m with an asymptotically uniform law on [0,2]. For F₄ there is no single natural-density law; the subsequential laws are an explicit family of translated, wrapped exponentials. Under logarithmic averaging the law is uniform for all q>2.

Here k=a−1 is the index of the read at modulus p^(fa), q=p^f. Ignore the exceptional initial read k=1. Let L_m be the least k≥2 congruent to m mod 2 for which the comparison is strictly negative. The cited transition theorem ensures that away from a vanishing neighborhood of a lattice tie, L_m is the first such lattice point above J_m. The claims here concern L_m−J_m, not the expanded permutation degree or any assertion about absolute shtukas.

## The sole rational entropy slope

Write the entropy equation as H(α)+α log q=log(q−1), with q a prime power >2. If α=A/B in lowest terms, with 0<A<B, exponentiating gives
$$
 (q-1)^B A^A(B-A)^{B-A}=q^A B^B.
$$
The integers A, B−A, B are pairwise coprime. Thus every prime factor of A or B−A must be p, and p cannot divide B: otherwise the left side would be coprime to p. Comparing all other prime valuations gives B=q−1. Moreover one of A and B−A is 1 and the other is a positive power p^s, s≥1, since the right side has positive p-valuation. Therefore p^f=p^s+2. This forces p=2, then s=1 and f=2. In the two possibilities with B=3, the valuation identity selects A=1 (if A=2, the right side has 2-valuation 4 and the left side 2). Conversely α=1/3 solves the equation when q=4.

## Exact location versus its phase

Let λ=log(q(1−α)/α), K=((1−α)/(1−(1−1/q)α))², and C=K/[α√(2πα(1−α))]. The known center is
$$
 J_m=\alpha m+\frac{(3/2)\log m-\log C}{\lambda}.
$$
One can quantify its vanishing ambiguity by O_q((log m)²/m). In the positive coefficient expansion of the source, divide by binom(m,k)q^k and write the ratio as the expectation of (m−k)(m−k−1)/[(m−Z)(m−Z−1)], with Z binomial of parameters k and 1−1/q. In the crossing window, the denominator is bounded below uniformly by a positive constant times m². The first and second derivatives with respect to Z are O_q(1/m) and O_q(1/m²). Taylor at the mean and Var(Z)=O(m) replace the expectation by its value at the mean with O_q(1/m) error. Its drift from K at k=αm+O(log m) is O_q(log m/m). Stirling and the entropy expansion now give the stated error in the log ratio, hence in the lattice ambiguity, since λ>0. The global sign control outside this window is the cited theorem.

Put X_m=(J_m−m)/2. If X_m stays away from integers by more than that vanishing ambiguity, then L_m−J_m=2(1−{X_m}). Write
$$
 X_m=\frac{\alpha-1}{2}m+\beta\log m+\delta,\qquad
 \beta=\frac{3}{4\lambda},\quad\delta=-\frac{\log C}{2\lambda},
$$
where braces denote fractional part.

If q≠4 the linear coefficient is irrational. For each fixed nonzero integer Fourier frequency, the linear phases have bounded geometric partial sums; summation by parts against the logarithmic phase is O_q,h(log M) up through M, since its successive differences are O_q,h(1/m). The Fourier criterion gives uniform fractional parts. The vanishing windows around ties have density zero by this uniform distribution. Mapping x to 2(1−x) proves the uniform overshoot claim.

## The locked F₄ phase

For q=4, λ=log 8, C=32/(9√π), and X_m=−m/3+β log m+δ with β=1/(4 log 2). Let θ be a subsequential limit of β log M+δ modulo 1. Along that subsequence, the empirical law for m≤M tends to
$$
 \operatorname{frac}(\theta+\beta\log U-J/3),
$$
where U is uniform in (0,1] and J uniform in {0,1,2}, independently. To see this, discard m/M≤ε temporarily and take ordinary Riemann sums on the three residue classes, then let ε decrease to zero. Every θ is attainable because β log M is unbounded and its successive increments tend to zero. The phase density before translation by θ is periodic with period 1/3, and on 0≤x<1/3 it is
$$
 \frac{\exp((x-1/3)/\beta)}{3\beta(1-\exp(-1/(3\beta)))}.
$$
It comes from wrapping β log U and averaging its three shifts. The density is bounded, so ties and the vanishing uncertainty do not affect any subsequential law. Distinct translations really do give different measures: the third Fourier coefficient is nonzero, because integrating U^(6π i β) gives 1/(1+6π i β). Applying x↦2(1−x) gives the claimed overshoot laws.

For logarithmic averaging give length m weight 1/m and divide by Σ_(m≤M)1/m. If the linear Fourier phase is nontrivial, partial summation makes the weighted sum bounded. If it is trivial, compare Σ m^(-1+2π i hβ) to its integral: the derivative is summable, and the integral is bounded because hβ≠0. Thus the nontrivial Fourier means vanish also for F₄.

## Replay and atlas connection

The following exact integer coefficient scan uses the orbit-polynomial formula from the [bounded-window proof](https://github.com/eliottcassidy2000/math/blob/a577bc9a8478af96f24634b864c01d206c2c83f1/research/grassmann_circuit_entropy_transition_odd_field_precision_reversals_20261214.md) and checks both the real center and the opposing-parity integer. For example at q=4,m=3,600, the center is 1,205.57211 and the first eligible negative index is 1,206. For q=3,m=400, they are 78.63543 and 80. The logarithmic sampling law is proved above, not inferred from the sweep.

```javascript
function test(){
 const lines=[];
 for(const q of [3,4,5,7,8]){
  const ex=BigInt(q),t=ex-1n;
  const Phi=x=>-x*Math.log(x)-(1-x)*Math.log(1-x)+x*Math.log(q);
  let lo=1e-15,hi=q/(q+1);
  while(hi-lo>1e-15){let x=(hi+lo)/2;if(Phi(x)<Math.log(q-1))lo=x;else hi=x;}
  const x=(hi+lo)/2,lam=Math.log(q*(1-x)/x),g=((1-x)/(1-x*(q-1)/q))**2,
   C=g/(x*Math.sqrt(2*Math.PI*x*(1-x)));
  function row(r){const v=[1n];for(let j=1;j<=r;j++)v.push(v[j-1]*BigInt(r-j+1)/BigInt(j));return v;}
  for(const m of [120,400,1200,3600]){
   const mu=x*m+(1.5*Math.log(m)-Math.log(C))/lam;
   const H=ex**BigInt(m-1), V=row(m), W=row(m-2), A=[];
   let first=null,near=[];
   for(let k=0;k<m;k++){
    A[k]=V[k]*ex**BigInt(k)-2n*(A[k-1]||0n)-(A[k-2]||0n);
    if(k>=3&&k%2===m%2){
     let p=H*(A[k]-(W[k]||0n)-ex*(W[k-1]||0n))+(A[k-1]||0n);
     let d=t**BigInt(m-1)*(H-1n)*(t*BigInt(k-1)-1n);
     if(p>d&&first===null)first=k;
     if(Math.abs(k-mu)<3){
       const log=v=>{const s=v.toString();return Math.log(Number(s.slice(0,15)))+(s.length-Math.min(15,s.length))*Math.log(10);};
       near.push([k,+(log(p)-log(d)-lam*(k-mu)).toFixed(6)]);
     }
    }
   }
   lines.push([q,m,+mu.toFixed(5),first,near]);
  }
 }
 return lines;
}
console.log(test());
```
