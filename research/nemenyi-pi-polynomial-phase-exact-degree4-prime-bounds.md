# Explicit prime and prime-power phase bounds for short modular polynomial arcs

Let S_d be the phase vectors `c=(c_1,...,c_d)` in `(R/Z)^d` for which
```
f(n)=Σ_{i=1}^d c_i binom(n,i),   ||f(n)||≤3/25 (n≥0).
```
The width is the two-decimal-digit difference margin for the 6/7 Cantor set. [Weyl's polynomial equidistribution theorem](https://doi.org/10.1007/BF01475864) implies that each phase vector is rational: irrationality of a binomial coefficient is equivalent to irrationality of at least one monomial coefficient, and the constant term is zero. We give explicit universal prime/prime-power bounds and evaluate the phase set for d<=4:
```
|S_1|=|S_2|=1, |S_3|=3, |S_4|=17.
```
For d=4 these are exactly the functions
```
f(n)=s\,1_{n\text{ odd}}/16 + r(n\bmod3)/9,quad
s,a,b\in\{-1,0,1\},\quad r(0)=0,r(1)=a,r(2)=b.
```
Admit s=0 with arbitrary a,b; if s=1 require a,b<=0; if s=-1 require a,b>=0. The three d=3 phases have s=0 and (a,b)=(0,0),(1,-1),(-1,1).

## Explicit local modulus bound for every degree

Write f(n)=A(n)/m in the ordinary monomial basis, with common denominator minimal, A(0)=0. For p^e||m, put m=p^e M. The p-primary polynomial f_p(n)=M^{-1}A(n)/p^e mod 1 (inverse taken mod p^e) has all its values in the same arc. Indeed any desired residue n mod p^e can be matched by an integer n' divisible by M using CRT, and then every other primary part of f(n') is zero. At least one nonconstant coefficient of the numerator of f_p is a p-unit. Thus it suffices to study P(n)/p^e, P in Z[n], deg P<=d, P(0)=0, at least one nonconstant coefficient a unit.

Put T_p=floor(log_p d)+v_p((d-1)!). Some derivative coefficient of P' has valuation at most floor(log_p d). Consequently at some n0 in {0,...,d-1}, t=v_p(P'(n0))<=T_p. For if all these d evaluations were divisible by p^(T_p+1), Newton interpolation of P' would force all coefficients of (d-1)!P' to be divisible by p^(T_p+1), contradiction. If e>=2T_p+2, write H=p^(e-t-1). Taylor expansion with integral coefficients gives
```
P(n_0+jH)\equiv P(n_0)+j p^{e-1}u (mod  {p^e},\qquad p\nmid u.
```
Higher terms vanish because 2(e-t-1)>=e. The p distinct equally spaced circle values do not fit in an arc of length 6/25. Thus necessarily e<=2T_p+1. In particular e<=1 at p>d.

To bound those larger primes, let k be the degree after reducing P modulo p. Then k>=1 and k<=d<p. If k=1 its additive-character mean is zero, contradicting the arc condition. Otherwise repeated Cauchy-Schwarz for the finite-field average gives
```
|\mathbb E_x e^{2\pi iP(x)/p}|^{2^{k-1}}
\le \mathbb P(h_1\cdots h_{k-1}=0)\le(k-1)/p .
```
Indeed after k-1 differences the polynomial is linear with coefficient k!a_k times the product of shifts; the average vanishes unless the product vanishes. On the given arc its real part is strictly greater than 1/2. Hence p<(d-1)2^{2^{d-1}}. (For d=1 no primes can occur.) Combine the bound with e<=2T_p+1 to obtain an explicit integer L_d, the product of these finitely many prime powers, divisible by the minimal monomial denominator of every phase in S_d. This proves finiteness quantitatively, without depending on a compactness isolation argument. Weyl's theorem is only used to convert an all-time phase into a rational one. It also gives a finite list of candidate binomial coefficient vectors, with denominators dividing L_d, and a period L_d d! sufficient to test each.

## Exact fourth-degree evaluation

For d=4, p>4 implies e=1. Each of the 2 floor(3p/25)+1 allowed residues has at most four preimages of any nonconstant polynomial mod p. Thus p<=4(2 floor(3p/25)+1)<=24p/25+4, giving p<=100. The only primes p>4 surviving the exact cardinality inequality are 11,17,19,43,59,67. On each, enumerate the values of f_p at n=1,2,3,4 in the allowed arc, f_p(0)=0. Interpolate by integral finite differences in the binomial basis, then check the remaining p-periodic values. All six primes admit only the zero word (counts of tested quadruples 81,625,625,14641,50625,83521 respectively). A zero local function at p>d cannot have a nonzero polynomial coefficient mod p.

The remaining primes 2 and 3 have bounds e<=7 and e<=5 respectively, so enumerate phase values in units 1/128 or 1/243. All smaller exponents divide those limits. The same four-value interpolation allows testing the possibly larger class of binomial polynomials at either limit: every ordinary polynomial at that denominator is included. At modulus 128 exactly three functions survive, the zero and ±1/16 times the odd-indicator. At modulus 243 exactly nine survive, functions of n mod 3 with values (0,a/9,b/9) for a,b∈{-1,0,1}. The primes5 and7 allow only zero phases since 3/25<1/7. This is an *upper* enumeration of candidates; all the listed functions are indeed polynomials of degree at most four modulo 1. For the odd indicator its fifth difference is a multiple of 16; for a three-periodic sequence, (E-1)^3=-3(E-1)-3(E-1)^2 in the shift algebra E^3=1, so (E-1)^5 vanishes modulo 9. Newton expansion gives the required binomial coefficients. This direct verification avoids any issue from allowing binomial charts larger than the original monomial denominator.

Combining primary functions demands the actual CRT overlap arc, not merely separate local membership. All six residues occur, with common denominator 144 and values 9s·1_odd+16r on that scale. The admissible threshold is floor(144·3/25)=17. Same-sign nonzero features give 25, excluded; opposite signs give 7, allowed. Thus 9 pure ternary phases, 2 pure dyadic nonzero phases and 6 mixed phases total 17. Computing the fourth difference yields zero exactly for s=0,a+b=0; in the two nonzero cases the third difference is nonzero. This gives the lower degrees. In particular the first nonzero phase occurs at degree 3, not the naively expected degree 5 (the latter has the independent quadratic-character example n^5/11).

The genuine nilpotent decimal orbit has further transports: multiplication of c by 10 and the binomial translation J=I+upper shift. The nonzero 2-primary feature cannot survive one multiplication by 10 inside S_4 (it would have denominator 8 and value ±5/8 rather than ±1/16). After this, the 3-primary phases are fixed by multiplication by 10. A closed phase condition 10^D c=Jc forces Jc=c, or f(n+1)-f(1)=f(n), so the three-periodic function is linear mod 1; the permitted arc rules out every nonzero such homomorphism. This is an exact phase classification, not yet an explicit finite-horizon bound or a source of approximants to pi.

## Replay

The forward iteration uses backward differences initialized from the last of five initial values; a period of m·24 suffices because every binomial(24m,j) for 1<=j<=4 is divisible by m. For primes >4 one may simply use period p. The code below completes the finite test (about thirteen million initial quadruples).

```js
function run(m,period){
 let a=Math.floor(3*m/25), count=0, checks=0, examples=[];
 for(let x=-a;x<=a;x++)for(let y=-a;y<=a;y++)for(let z=-a;z<=a;z++)for(let w=-a;w<=a;w++){
  checks++;
  let b0=w,b1=w-z,b2=w-2*z+y,b3=w-3*z+3*y-x,b4=w-4*z+6*y-4*x,ok=true;
  for(let j=5;j<=period+4;j++){
    b3=(b3+b4)%m;b2=(b2+b3)%m;b1=(b1+b2)%m;b0=((b0+b1)%m+m)%m;
    if(b0>a&&b0<m-a){ok=false;break;}
  }
  if(ok){count++;examples.push([x,y,z,w]);}
 }
 return {m,count,checks,examples};
}
for(let p of [11,17,19,43,59,67]) console.log(run(p,p));
for(let m of [128,243,5,7])console.log(run(m,24*m));
```

Archive connections: [single-prime Frobenius denominator growth](https://github.com/eliottcassidy2000/math/commit/6fb6a619b4d6b4016ba19434f20adef862998f47), [prime-power finite-difference visibility](https://github.com/eliottcassidy2000/math/commit/873663a9e990e2786a8f242c447d224f25cedd0d), [p-adic Vandermonde address cost](https://github.com/eliottcassidy2000/math/commit/8df7ed1208bc9e05c75ec81c5897e697969d33c1). The proof couples derivative precision, cyclic finite-difference torsion, and a literal mixed-prime arc inequality rather than a scalar valuation count.
