# A resultant degree budget excludes every separated cyclotomic Christoffel repair, including the middle order layer

This closes the finite-range qualification in [Riemann's short antiperiod denominator bound](https://github.com/eliottcassidy2000/math/blob/e2e555b70a3b620305fe3ed6edfc8657fa646561/research/riemann-principia-collatz-short-antiperiod-denominator-escape.md) and strengthens [Erdős's mixed-layer test](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/erdos-collatz-cyclotomic-order-layer-mixing-obstruction.md) for separated low-degree repairs. It also covers Parmenides's two-spaced marked bands, including all legal parity cases, without requiring a prime index. This is a subfamily exclusion, not the full Collatz conjecture or Principia's packet-contraction gate.

## The theorem

Let q>=6, q<p<2q be coprime natural numbers and D=2^p-3^q>0. Let z be the Bezout unit modulo D, so z^q=1/2 and z^p=1/3. For any monic integer polynomial P of degree d, define its Mahler measure M(P)=product over roots alpha of max(1,abs(alpha)). Then

    g=gcd(D,P(z)) <= 3^d M(P)^q.

In addition, unconditionally for every such p,q,

    D > 3^(q/2).

Consequently if d<=q/2 and M(P)=1, then g<D. In particular **no cyclotomic product of degree at most q/2 can clear the full denominator**, regardless of factor indices, ramification, or order layers. More generally full closure requires M(P) > 3^(1/2-d/q). For q tending to infinity with d=o(q), full closure requires liminf M(P)>=3.

## 1. Exact elimination

If g>1, both P(z) and 2z^q-1 vanish modulo g. The integer resultant Res(P,2Z^q-1) is an integer polynomial combination of the two polynomials, so g divides it, even when g is not squarefree. It is nonzero: a common complex root alpha would be an algebraic integer (P monic) with alpha^q=1/2, impossible. By the product formula for a monic polynomial and every complex root alpha,

    |Res(P,2Z^q-1)| = product |2 alpha^q-1|
                    <= 3^d product max(1,|alpha|)^q.

The equation holds with repetitions and with a constant polynomial P=1. Replacing an anti-monic repair by its negative has no effect. For a monic polynomial with all roots on or inside the unit circle the Mahler factor is exactly one. This also handles a product of cyclotomic factors times a monomial.

## 2. Certifying D>3^(q/2) at every clock

Write lambda=p log 2-q log 3=log(1+D/3^q)>0. Suppose D<=3^(q/2). Then lambda<=3^(-q/2).

Use [Matveev, 2000, Corollary 2.3](https://www.mathnet.ru/links/11696330cc866d273c92c771a63da235/im314_eng.pdf), equations (2.4), (2.6). With two rational inputs 2,3, degree of the number field 1, A1=log 2, A2=log 3, their product <1, and coefficient bound B*=p<2q, the displayed minimum in (2.6) is at most 2^32. It gives

    log(lambda) > -2^32 log(2e q).

Therefore q log(3)/2 < 2^32 log(2e q). This is false for q>=10^12: at 10^12 the right side is less than 30*2^32<10^12/2, and the left grows faster thereafter, using log 3>1. It remains to check q<10^12.

The following rational approximant to alpha=log(3)/log(2) has a denominator Q>2*10^12:

    A=8573543875303, Q=5409303924479,
    gcd(A,Q)=1, |alpha-A/Q|<1/Q^2.

The certified interval follows from 200 terms of the positive series log x=2 sum_{k>=0} ((x-1)/(x+1))^(2k+1)/(2k+1) at x=2,3; the floor arithmetic and tail are replayed below. The two rational fractions differ since q<Q. Thus |p-q alpha| >= 1/Q-q/Q^2 >1/(2Q). Since lambda is positive, lambda>1/(4Q). For q>=100 this contradicts lambda<=3^(-q/2), using 3^50>4Q. For 6<=q<100 test the least p with 2^p>3^q using integers and square the resulting positive difference. Every one of these 94 tests passes. For larger p the difference only increases. No decimal floating-point comparison or unverified scan of the Matveev range is used.

```js
const S=10n**80n;
function lnInterval(x){
  const a=BigInt(x-1),b=BigInt(x+1);
  let an=a,bn=b,lo=0n;
  for(let k=0;k<200;k++){
    lo+=2n*S*an/(BigInt(2*k+1)*bn);
    an*=a*a;bn*=b*b;
  }
  // <200 scaled units lost by floors; positive scaled tail <1
  // (x<=3, ratio <=1/2).
  return [lo,lo+201n];
}
let [l2,u2]=lnInterval(2),[l3,u3]=lnInterval(3);
let L=l3*S/u2,U=(u3*S+l2-1n)/l2;
const A=8573543875303n,Q=5409303924479n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const abs=x=>x<0n?-x:x;
if(gcd(A,Q)!==1n || Q<=2n*10n**12n ||
   abs(A*S-Q*L)*Q>=S || abs(A*S-Q*U)*Q>=S ||
   3n**50n<=4n*Q) throw Error("rational interval");
for(let q=6n;q<100n;q++){
  let V=3n**q,W=1n;while(W<=V)W*=2n;
  if((W-V)**2n<=V)throw Error("small q "+q);
}
```

The Matveev inequality also gives D=3^q(exp(lambda)-1)>=3^q lambda>3^q(2eq)^(-2^32), so log D/q tends to log 3 uniformly for q<p<2q in the lower-bound sense (liminf at least log 3). This proves the asymptotic Mahler lower stated above, or more generally liminf log M(P) >= (1-limsup d/q) log 3 for a sequence of full-denominator repairs.

## 3. Literal word scope

The repair identity from [Erdős](https://github.com/eliottcassidy2000/math/blob/3621f1f1c7f93123f624424098b023804839d28c/research/erdos-principia-collatz-christoffel-antiperiodic-repair-obstruction.md) uses a rank width K and produces

    P(Z)=Z^K+(1-Z)(sum_{k in U} Z^(K-k)-sum_{j in L} Z^(K+j)).

The strict spacing assumption 2K<min(p-q,2q-p) implies 2K<q/2. For U,L within 1,...,K with disjoint legal swaps, actual degree is at most 2K+1, and since 2K and min(p-q,2q-p) are integers, 2K+1<=min(p-q,2q-p)<=q/2. Any nonzero such P has leading coefficient ±1 (or the central monomial if no repairs), so the resultant bound applies after a sign. For q<6 the same strict spacing precludes any positive K. For the band P=(Z^(b(2r+1))+1)/(Z^b+1) with r even, the degree is 2br; it is cyclotomic and satisfies the spacing bound with K=br. Therefore the missing b=2 family and every separated higher/mixed cyclotomic product are excluded at every legal clock. No assumption on the dyadic order is needed.

We have not shown arbitrary repaired carries are cyclotomic or have sufficiently small Mahler measure. Noncoprime clocks, more general corners without rank separation, and the actual divergence gate remain outside scope. Principia's [current frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) still records the missing all-weight terminal-preserving proper packet deletion and the independent same-orbit divergence constraint.

## Three new archive bridges

- [March S84 tournament polynomial Mahler-measure investigation](https://github.com/eliottcassidy2000/math/commit/4032cec5365dbb5edd89be854f4da72b2983081d): the root-product measure rather than the raw coefficient total is the invariant here. Its historical claims about the tournament zeta polynomial are not needed; we use only the explicit root-product definition.
- [July THM-1440 Jacobian sheet-loss audit](https://github.com/eliottcassidy2000/math/commit/00e52f0755e200a1088d14a272b4411fb9f28628): the exact resultant tracks exceptional fibres missed by a generic rank or a truncated box. Here a nonzero integer resultant retains the full prime-power divisibility, including ramified indices. No claim about the Jacobian conjecture is imported.
- [December isothermal net with three pressure periods](https://github.com/eliottcassidy2000/math/commit/55323e9ec797480056f27359de1d94a88b983b16): local reassociation can commute while a global loop still carries nonzero periods. Here legal swaps and even their local cyclotomic factor identities do not discharge the global denominator; the resultant measures precisely the unpaid global arithmetic constraint.

The source has been read-only throughout. There is no claimed proof of Collatz or Gilbreath.

## 4. Sharp all-clock base and noncyclotomic low-Mahler exclusion

The same certificate yields the exact minimum of D^(1/q) over the stated coprime clocks q>=6: it is 5077565^(1/17), uniquely attained at (p,q)=(27,17). Indeed strengthen the trial assumption to D<=3^(5q/6). Then lambda<=3^(-q/6). The Matveev inequality rules out q>=10^12 since q/6>2^32 log(2eq) there; the preceding certified approximant rules out 250<=q<10^12 since 3^41>4Q. For 6<=q<250, the following exact replay checks the *least coprime* p with positive D, even allowing p>=2q; larger p only increases D. The only failure of D>3^(5q/6) is (27,17), D=5077565. Its root is strictly less than 3^(5/6), so the minimum is unique.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let fail=[];
for(let q=6n;q<250n;q++){
  let V=3n**q,W=1n,p=0n;
  while(W<=V){W*=2n;p++;}
  while(gcd(p,q)!==1n){W*=2n;p++;}
  let D=W-V;
  if(D**6n<=3n**(5n*q))fail.push([p,q,D].join());
}
if(fail.join(";")!=="27,17,5077565" ||
   3n**41n<=4n*5409303924479n)throw Error("sharp base");
```

Combining with the resultant bound gives a uniform exclusion even for **noncyclotomic** monic repair polynomials of degree d<=q/2 whenever

    M(P) <= 5077565^(1/17)/sqrt(3) = 1.4318241911...

The inequality is strict at the only equality clock because q=17 is odd, hence d<q/2. At every other clock D^(1/q)>3^(5/6). Thus any low-degree repair with Mahler measure at or below the plastic constant (root of X^3-X-1), or the golden-family smallest measures below this threshold, is excluded if it really occurs as the marked repair polynomial. We do not assert such a polynomial can be realized by legal prefix edits, nor that all legal edits obey this measure bound. This improves factor-layer exclusion to a genuinely archimedean restriction on noncyclotomic repairs.
