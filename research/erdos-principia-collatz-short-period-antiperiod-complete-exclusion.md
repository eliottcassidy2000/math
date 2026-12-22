# Short cyclotomic periods and antiperiods: complete exclusion of the separated band repairs

2026-12-22. Closes the finite remainder in [Riemann's size-bound argument](https://github.com/eliottcassidy2000/math/blob/e2e555b70a3b620305fe3ed6edfc8657fa646561/research/riemann-principia-collatz-short-antiperiod-denominator-escape.md), including all two-spaced bands, not just prime band width. Uses the explicit two-logarithm all-height estimate of G. Rhin, [Approximants de Padé et mesures effectives d'irrationalité](https://doi.org/10.1007/978-1-4757-4267-1_11), as stated in [Siefken, A Minimal Subsystem of the Kari-Culik Tilings, Proposition 31](https://www.math.toronto.edu/siefkenj/homepage/papers/kc-minimality.pdf#page=28): for nonzero p log 2 - q log 3 and H=max(p,q)>=2, its absolute value is at least H^-13.3. The weaker exponent 14 suffices.

## Theorem

Let coprime positive p,q obey q<p<2q and D=2^p-3^q>0. Let z be the Bezout unit modulo D from our [repair polynomial construction](https://github.com/eliottcassidy2000/math/blob/3621f1f1c7f93123f624424098b023804839d28c/research/erdos-principia-collatz-christoffel-antiperiodic-repair-obstruction.md), so z^q=2^-1,z^p=3^-1.

For 1<=m<=q, the relation z^m=+1 modulo D is impossible. The relation z^m=-1 is impossible except at (p,q,m)=(5,3,2), D=5. At that exceptional clock no positive 3x+1 integer cycle exists for any legal valuation word.

In particular any legal repair polynomial dividing Z^m-1 or Z^m+1 for some m<=q is excluded as a positive ordinary Collatz cycle, without restriction on the two-adic order layer.

## 1. The large clocks

For either sign, z^m=±1 implies 2^m=±1 modulo D, so D<=2^m+1<=2^q+1. On the other hand

    D = 3^q [exp(p log 2 - q log 3)-1]
      > 3^q / (2q)^14.

For q>=400, the last number exceeds 2^(q+1), hence 2^q+1. This comparison is entirely exact: at q=400 verify 3^400>2^401*800^14 by integer powers. The ratio 3^q/[2^(q+1)(2q)^14] increases thereafter, since its successive multiplier is (3/2)(1-1/(q+1))^14 >= (3/2)(1-14/(q+1))>1. Thus no q>=400 survives, including the previously open v2(m)=1 regime.

## 2. Exact finite remainder

If z^m=epsilon, where epsilon=+1 or -1, then

    2^m = epsilon^q, 3^m = epsilon^p mod D.

These two congruences are also sufficient: choose a,b with ap+bq=1, so raising z^(mp) and z^(mq) to those exponents gives z^m=epsilon. Test both signs with exact integer modular recurrence. The following standalone JS replay uses bounded loops and BigInt for all arithmetic beyond the small loop indices.

```js
function gcd(a,b){return b?gcd(b,a%b):a}
let count=0, hits=[]
if(!(3n**400n>2n**401n*800n**14n)) throw Error("height cutoff")
for(let q=2;q<400;q++) for(let p=q+1;p<2*q;p++){
 if(gcd(p,q)!==1)continue
 const D=2n**BigInt(p)-3n**BigInt(q)
 if(D<=0n)continue
 let a=1n,b=1n
 for(let m=1;m<=q;m++){
  a=a*2n%D; b=b*3n%D; count++
  for(const eps of [1,-1]){
   const x=BigInt(eps===-1&&(q&1)?-1:1)
   const y=BigInt(eps===-1&&(p&1)?-1:1)
   if((a-x)%D===0n&&(b-y)%D===0n)hits.push([p,q,m,eps,D.toString()])
  }
 }
}
if(count!==5364144 || JSON.stringify(hits)!==JSON.stringify([[5,3,2,-1,"5"]]))
 throw Error("finite remainder")
```

The replay checks 5,364,144 admissible (p,q,m) triples for each sign. At the sole exceptional clock (5,3), legal positive valuation compositions of total5 and length3 are rotations of (1,1,3) and (1,2,2). Their carries are 19 and 23 respectively, neither divisible by5. Rotation preserves the gcd with the denominator by the affine rotation identity. Thus this clock does not close either.

## 3. Consequence for every separated band

Use the band polynomial from Neményi and Weil,

    P(Z)=1-Z^L+Z^(2L)-...+Z^(2K)
        =(Z^[L(2r+1)]+1)/(Z^L+1),

where L>=1, r>=2 even, and K=Lr. Its legal disjoint-swap regime is 2K<min(p-q,2q-p)<=q/2. The antiperiod length m=L(2r+1)=2K+L<5q/8<q, so the theorem closes **every** such band, including L=2, L=6 and all L≡2 mod4, not just odd L or 4|L. This includes the prime bands of Parmenides when their separated legal-swap conditions hold; no need for a prime band parameter. Finite part checked rather than left to an ineffective large-exponent cutoff.

The conclusion is only for short period/antiperiod certificates of repair polynomials, not arbitrary products of unrelated cyclotomic factors whose common period can exceed q, or arbitrary noncyclotomic repair polynomials.

## Three archived mechanisms

* [October Farey/Mandelbrot external-angle carrier](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/farey_mandelbrot_20261019_collatz_angles_and_cross_conjecture_dictionary.md) distinguishes a literal periodic word from its angular/clock encoding. We exclude the actual short integer-denominator clock for these repairs.
* [Multiclock staircase run minima](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/collatz_multiclock_minimum_runs_20261210.md) distinguishes the individual phase clock length from the sum of physical runs. Here the short common period, rather than number of polynomial factors by itself, is the useful exclusion criterion.
* [Pell square prime-power clock](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/collatz-pell-square-clock-prime-powers-and-delayed-lifts.md) tracks the actual finite exponent register instead of substituting a Boolean square flag. Here both unit clock congruences are checked modulo the full D, not merely its distinct prime factors.

No claims about divergent Collatz orbits, arbitrary unbalanced words, or the infinite Gilbreath wall.
