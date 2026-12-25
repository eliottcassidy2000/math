# Every cyclotomic zeta has its complete reduced pole lattice

The [quadratic pole theorem](https://github.com/eliottcassidy2000/each-problem/commit/2085956a1ca0eb4f05e6e06085387317b17883ee) asked whether higher real-axis poles could cancel. They cannot. The decisive argument is a unique smallest p-adic valuation, not positivity of the real residues.

## Theorem

For any integer N≥2 and real algebraic B>1, let
    Z_(N,B)(s)=sum_{k≥0} Φ_N(B^k)^(-s).
Put R=rad(N), r=N/R, d=φ(R), D=φ(N)=rd. Then this function continues meromorphically to C with simple poles **exactly** at
    s=−j/d + 2π i l/(D log B),  j≥0, l∈Z.
In particular the apparent extra real lattice rungs in a naive degree-D Taylor expansion are absent for nonsquarefree N, and no poles cancel in the reduced lattice.

## Universal denominator lemma

Let P(z) in Z[z] be monic of degree d, with P(0)=1 and linear coefficient ε=±1. Define
    a_j=[z^j] P(z)^(j/d).
Then a_j is nonzero for every j≥0. More precisely, if j/d=A/C in lowest terms and a prime ℓ divides C,
    v_ℓ(a_j)=−j v_ℓ(C)−v_ℓ(j!).
If C=1 then a_j=1, since P^A has degree j and leading coefficient 1.

Proof for C>1. Expand by the binomial theorem:
    a_j=sum_{h=0}^j binom(A/C,h) [z^j](P(z)−1)^h.
The bracket is integral. For ℓ|C every factor A−iC is an ℓ-unit, so v_ℓ(binom(A/C,h))=−h v_ℓ(C)−v_ℓ(h!). This is strictly decreasing in h. The last bracket, at h=j, is exactly ε^j, an ℓ-unit. The last term therefore has strictly smaller valuation than *every* other summand. It cannot cancel. This proves the exact valuation and nonvanishing. The argument also works whenever the linear coefficient is an ℓ-unit for some prime dividing C.

## Application to analytic continuation

First assume N squarefree. P=Φ_N is monic, with constant 1 and coefficient of z equal to −μ(N)=±1; this follows straight from the product Φ_N(z)=prod_{m|N}(1−z^m)^(μ(N/m)) for N>1. Define c_j(s)=[z^j]P(z)^(-s). It is a rational polynomial of degree j, with leading coefficient (−ε)^j/j!. For B>1 and Re s>0, reciprocity of Φ_N gives
    Z_(N,B)(s)=P(1)^(-s)+sum_{j≥0} c_j(s)/(B^(ds+j)−1).
On every compact s-set, select 1/B<ρ<1. P has no zeros in |z|<1; the analytic logarithm with log P(0)=0 yields a uniform Cauchy bound |c_j(s)|≤Cρ^(-j). This proves normal convergence away from the discrete possible lattice. At a possible pole s0=−j/d+2π il/(d log B), the residue is c_j(s0)/(d log B).

For l=0 the denominator lemma gives exactly c_j(−j/d)=a_j≠0. For l≠0 and algebraic B, Gelfond–Schneider says 2π il/log B is transcendental, since B raised to that exponent is 1 and the nonzero imaginary exponent cannot be rational. Subtracting the rational real part and scaling by d shows s0 is transcendental. The nonzero rational polynomial c_j cannot vanish at s0. Thus every reduced lattice pole is genuine and simple.

Finally Φ_N(z)=Φ_R(z^r), as follows from the root-order characterization (or the cyclotomic product formula). Therefore Z_(N,B)=Z_(R,B^r), with degree d and base B^r, giving the asserted exact lattice. For nonalgebraic B the real poles are still all present; the nonreal polynomial-root test is unchanged but transcendence is not guaranteed.

## Real residues need not be positive

The quadratic case has positive residues. This property does not extend to all prime cyclotomic orders: for Φ_11 (degree ten), the first negative a_j is at j=56 among j≤180 (j=57 and 58 also negative). Yet the denominator lemma excludes zero there and at every later j. Thus positivity is a genuinely special feature, not a necessary route to pole survival.

Exact integer replay for primes p≤31 comparing signs at j≤180. Let A_k=d^k k! [z^k](1+...+z^d)^(j/d). Differentiating gives the integer recurrence below.
```js
function numerator(d,j){
 let A=[1n],D=BigInt(d),J=BigInt(j),mult=[1n];
 for(let k=1;k<=j;k++)mult.push(mult[k-1]*D*BigInt(k));
 for(let k=1;k<=j;k++){
  let a=0n;
  for(let i=1;i<=Math.min(d,k);i++)
   a+=(J*BigInt(i)-D*BigInt(k-i))*A[k-i]*(mult[k-1]/mult[k-i]);
  A.push(a);
 }
 return A[j];
}
for(let d of [2,4,6,10,12,16,18,22,28,30]){
 let neg=[],zero=[];
 for(let j=1;j<=180;j++){
  let a=numerator(d,j);
  if(a<0n)neg.push(j);else if(a===0n)zero.push(j);
 }
 console.log({p:d+1,firstNegative:neg[0]??null,zeros:zero});
 if(zero.length)throw Error("unexpected cancellation");
}
```
The first negative index in those ranges for primes 3,5,7 is absent, then for 11,13,17,19,23,29,31 respectively 56,57,73,70,83,103,110. Finite positivity through 180 is not a theorem of all-j positivity for p=5,7.

## Dictionary

[Primitive cluster Lambert coefficient](https://github.com/eliottcassidy2000/math/commit/dd4bcd0e7e423b15eea6a3516b587bff6693edc3) sums primitive repunit directions with Möbius gcd weights. Here squarefree reduction also labels the true primitive lattice before summing. [Named CRT escape atlas](https://github.com/eliottcassidy2000/math/commit/b37e1e61cd2b279e152895402392690583876dcc) and [literal p-primary line denominator](https://github.com/eliottcassidy2000/each-problem/commit/3208260421845ba8025d2bbd047ddf218a75f495) both distinguish integral saturation from a rational read: a *single* uniquely priced denominator layer forbids cancellation. Lagrange inversion can still describe the magnitude/sign sequence, but is not needed for nonvanishing. The theorem concerns poles of a geometric-sequence zeta, not Riemann/Dirichlet RH or exact special-value arithmetic.
