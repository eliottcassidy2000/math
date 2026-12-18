# Odd wheels mix the even Gray first-hit addresses at a sharp logarithmic scale

The [radix-four earliest-hit chart](https://github.com/eliottcassidy2000/math/blob/916e9d7dbffdee411c0395f58d217d02e9afad81/research/heraclitus-gilbreath-earliest-gray-fiber-radix-four-carries.md) puts the marked even-order Gray addresses in bijection with independent fair digits 0,1 in base four, up to an affine change with multiplier 2. That multiplier is invertible on every odd wheel. The induced law on an odd modulus q is thus the law of X_m=Σ_(0≤j<m) B_j 4^j mod q, where B_j are independent fair bits.

**Result.** For every odd q≥3 the variation-distance mixing scale is at most O(log q log log q), uniformly in q. This order cannot be improved for all wheels: for q=4^d−1 and every fixed 0<ε<1, the variation distance tends to 1 through
```
m = d floor((1−ε) log d / (2 |log ρ|)),
ρ = ∏_(s≥1) cos(π/4^s) = 0.6926289… .
```
The lower constant here is about 1.36143 times d log d; no matching upper constant is claimed. This is a residue law on the model first-hit family, not an occurrence claim for actual prime windows. It is the multiplier-four, two-step analogue of the [Chung–Diaconis–Graham affine-walk method](https://fanchung.ucsd.edu/mypaps/fanpap/88walks.pdf); below is a direct proof for the digits and modulus of this chart.

## Upper bound: count the base-four changes

Let d=ceil(log_4 q), e(u)=exp(2π i u), and f(u)=(1+e(u))/2. In a d-step block the Fourier magnitude at frequency k is
```
L(k)=∏_(j<d) |f(4^j k/q)|.
```
The first d fractional base-four digits of k/q determine k. For k≠0 the word is neither all zero nor all three. Flag each digit 1 or 2, and also each 0↔3 transition at the later digit. A middle digit makes its own Fourier factor at most cos(π/4); an extreme transition makes the factor at the earlier digit at most η=cos(3π/16). These charges use distinct factors. If a word has J flags then L(k)≤η^J. There are at most 2·6^J binom(d,J) such words: choose the flag positions; a flagged position has at most three choices, an unflagged position is forced unless it is the first digit or follows a middle digit, and those exceptions cost at most 2^(1+J). This deliberately overcounts when the first digit is flagged.

At m=ld, frequency-rotation by each block is a permutation, so Hölder across the l blocks bounds the sum of squared nontrivial Fourier coefficients by
```
Σ_(k≠0) L(k)^(2l) ≤ 2[(1+6η^(2l))^d−1].
```
Parseval and Cauchy–Schwarz bound four times squared variation distance by this last expression. Thus l=O(log(d/ε)) blocks suffice for variation distance at most ε, with an absolute implied constant for 0<ε<1. Any leftover steps cannot increase variation distance: X_m has the same law as the affine recursion multiplying by 4 then adding a fair bit, which preserves uniform measure.

## Lower bound: the rotating wheel keeps a whole packet of biased frequencies

Take q=4^d−1 and put θ_i=4^i/q, 0≤i<d. Define λ(k)=∏_(i<d) f(k θ_i). One complete block is invariant under multiplying frequencies by 4, and l complete blocks have Fourier coefficient λ(k)^l. For the test statistic Z(x)=Σ_(0≤i<d) e(4^i x/q), the mean under uniform is 0 and its squared L² norm is d, by distinctness of the frequencies. Under the walk its mean is d λ(1)^l and |λ(1)|→ρ>0.

For 1≤s<d,
```
|λ(4^s−1)−|λ(1)|²| ≤ π² Σ_(i<d) θ_i θ_(i+s mod d)
                    ≤ C 4^(−min(s,d−s)).
```
For the first bound, replace the corresponding factors f(u−v) by f(u)f(−v) in a telescoping product. Their difference is (1−e(u))(1−e(−v))/4. The second follows by splitting the inner sum at the wrap and summing the two geometric series. Raising to the lth power costs at most a factor l; the trivial bound 2 is useful at small cyclic distances. The variance of the complex statistic under the walk is therefore at most C d log(l+2): sum min(2, C l 4^(−min(s,d−s))) over the cyclic distances, and add the d diagonal terms.

At the stated l, the squared mean is d^(1+ε+o(1)), dominating both variances. The event |Z|≥d|λ(1)|^l/2 then has probability tending to one on the walk and to zero under uniform, by Chebyshev. This yields the asserted lower bound without a primality hypothesis on the wheel modulus. For comparison, reading modulo 4^a recovers exactly the lowest a signed digits and never approaches uniform on that full dyadic ring. Fast mixing on odd wheels does not imply losing the marked powers of two.

## Sums of survivors and a finite replay

At q=4^d−1, when d divides m, the sum of k independent fair-digit addresses, after removing the common affine normalization, has exactly the walk law at time km. Concatenate the k digit strings: all starting powers of 4 are congruent to one. In particular the modular probability of equal k-sums is q^(-1) times one plus the nonzero squared Fourier mass at time km. This connects the additive-carry energy to a specific odd-wheel resolution without identifying equality modulo q with integer equality. The [Lucas first-zero lock](https://github.com/eliottcassidy2000/abstract-structures/blob/d78706798f643220deaf8b48069f4ceafb9c053c/abstract-concepts/gilbreath-dyadic-collar-first-zero-lucas-lock.md) is the dyadic address contrast; the [unsigned-future quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/7133a6fe418514ae6edc0e178c13232abf7153a6/concepts/exact-vs-noisy-traces/gilbreath-balanced-collar-unsigned-future-exact-quotient.md) warns not to identify a lost signed digit with a raw residue read.

```js
function law(q,m){
 let A=Array(q).fill(0n); A[0]=1n;
 for(let j=0;j<m;j++){
  const B=Array(q).fill(0n);
  A.forEach((v,i)=>{B[4*i%q]+=v;B[(4*i+1)%q]+=v;}); A=B;
 }
 return A;
}
for(let d=1;d<=4;d++){
 const q=4**d-1, m=2*d, P=law(q,m), Q=Array(q).fill(0n);
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)Q[(a+b)%q]+=P[a]*P[b];
 if(Q.join()!==law(q,2*m).join())throw Error("wheel concatenation");
}
for(let q=3;q<=101;q+=2){
 const d=Math.ceil(Math.log(q)/Math.log(4)),eta=Math.cos(3*Math.PI/16);
 for(let l=1;l<=4;l++){
  const A=law(q,d*l), N=2**(d*l);
  const E=A.reduce((s,x)=>s+(q*Number(x)/N-1)**2,0)/q;
  if(E>2*((1+6*eta**(2*l))**d-1)+1e-9)throw Error("Fourier bound");
 }
}
```
