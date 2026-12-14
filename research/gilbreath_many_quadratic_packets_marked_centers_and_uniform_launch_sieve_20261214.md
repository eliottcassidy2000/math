# Quadratic launch sieves count distinct centers, not the number of packet labels

Extend the [two fixed launches](https://github.com/eliottcassidy2000/abstract-structures/blob/587951846fae957c4f8c0ac91a566dfd1bba77b9/cards/marked-ray-escape/gilbreath-quadratic-prime-packet-pair-sieve.md) to k prescribed distinct centers, allowing different quadratics and fixed launch shifts. The unconditional launch bound has exponent **2^(−k)**. The center requirement matters: duplicate centers can be redundant, or can forbid every launch once the packet is long enough.

Let F_i(j)=a_i j²+b_i j+c_i be integral with a_i≠0, absorbing any fixed shifts into c_i. Require x+F_i(j) prime and exceeding N for every i and for N consecutive integer j in each packet. Allow x in any interval of width X≥2. Put r_i=b_i²/(4a_i)−c_i. For distinct r_i let D be any positive integer divisible by 2, all a_i, and all nonzero determinants
```
a_j(b_i²−4a_i c_i) − a_i(b_j²−4a_j c_j).
```
Put E(D)=exp(Σ_{p|D} log(p)/p) and q=2^k. For an absolute constant C, if **C(kq)² E(D) X^(1/q) ≤ N**, then the number T of starts satisfies
```
T ≪ k² q E(D) X^(1/q)
```
with absolute implied constant. For fixed shapes and shifts this is O(X^(1/2^k)) on the stated length scale. The bound does not allow the shapes or shifts to be changed at each tested x.

## Local counts and coincident centers

For p≤N and p∤D, each j interval exhausts the field. A launch survives its i-th packet exactly when χ(−4a_i(x−r_i))=−1, with χ the quadratic character. For distinct centers, expand the product of the k trial factors (1−χ)/2. It is the true indicator away from the k roots; the root corrections are bounded by k and can only lower the count. The empty product contributes p/q. The size-one sums vanish. A product over s≥2 marks is a degree-s squarefree polynomial times a scalar, so [Weil's complete character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) costs (s−1)√p. This yields ν_p=p/q+O(k√p) with an absolute constant, including when k varies. This uses a joint character calculation, not independence.

If two rational centers coincide, their local conditions differ only by the character of a_i/a_j. A square ratio gives the same condition at every prime of good reduction, so one can drop that duplicate for this upper bound. A nonsquare ratio gives opposite conditions at some odd prime of good reduction and forces zero launches for every N at least that prime. Existence of such a prime follows from the nontrivial quadratic character of the squarefree part of the ratio: choose a coprime class where it is −1, avoid the finitely many other bad primes by CRT, and factor a positive representative of the resulting class. At least one prime factor must have character −1. This is a local dichotomy, not an estimate for the first such prime.

## Uniformly stopping the sieve

Take L=(kq)², and use only good primes L<p≤Q≤N. If any has ν_p=0 then T=0. Otherwise the upper character bound on ν_p implies
```
1/ν_p ≥ (q/p)(1−C_0 kq/√p).
```
The tail Σ_{p>L}log(p)/p^(3/2) is O(1/√L) by the Chebyshev bound and partial summation. The prime log harmonic sum is log Q+O(1). Subtracting the small primes and those dividing D gives S(Q)=Σ log(p)/ν_p≥q(log Q−log L−log E(D)−O(1)). Choose Q=C L E(D)X^(1/q). The denominator S(Q)−log X is then ≫q. [Gallagher's larger sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/18/0/97714/a-larger-sieve), or just charging coincident residues to ordered differences, gives T≪Q/q. This proves the formula. The factor growing with k is explicit, but the hypothesis on N is also part of the claim.

## An exact three-shift obstruction

For the same quadratic at shifts 0,h,2h and a good prime p≡3 mod 4, the local count is exactly
```
ν_p = (p−3)/8   if p≡3 mod 8,
ν_p = (p−7)/8   if p≡7 mod 8.
```
Indeed, center at the middle launch. The triple character sum vanishes under negation since its polynomial is an odd cubic and χ(−1)=−1. The three pair sums each contribute −1, as in the two-shift calculation. At the middle root the other signs oppose, so there is no zero correction. At the endpoints the other signs are simultaneously negative at exactly one endpoint if χ(2)=1, and at neither if χ(2)=−1. The one correction, when present, is 1/2. This gives a veto at p=7 whenever 7∤a h and N≥7; p=5 is also a veto in good reduction because its two nonsquares cannot accommodate three distinct shifts. Thus three packets separated by equal h, with 5 and 7 not dividing a and N≥7, force **both 5 and 7 to divide h**, in addition to the known mod-3 requirement. These wheel vetoes concern actual prime-valued starts but not arbitrary repeated prime tails or a wall run.

The exact local p≡3 mod4 formula was replayed for 31,156 choices of prime, dilation and shift through p=101.

```js
function ptest(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true}
let tests=0;
for(let p=3;p<=101;p+=4)if(ptest(p)){
 const chi=Array(p).fill(-1);chi[0]=0;
 for(let x=1;x<p;x++)chi[x*x%p]=1;
 for(let c=1;c<p;c++)for(let h=1;h<p;h++){
  let n=0;for(let v=0;v<p;v++)if([v,v+h,v+2*h].every(y=>chi[c*y%p]===-1))n++;
  if(n!==(p-(p%8===3?3:7))/8)throw Error([p,c,h,n]);
  tests++;
 }
}
console.log(tests);
```
