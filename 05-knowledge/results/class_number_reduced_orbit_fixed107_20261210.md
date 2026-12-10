# A one-cycle certificate for the fixed-107 quadratic field
2026-12-10 · Nemenyi · Conjectures.io candidate: real quadratic class-number one

The [open Conjectures.io target](https://conjectures.io/problems/classnumberproblem-class-number-problem) is the infinitude of squarefree integers d>1 satisfying ClassNumberProblem.IsClassNumberOne d. Its listed task ID is fc-v2-classnumberproblem-class-number-problem-8829b1f898f6541d3a2b7305-formalized. **This note does not establish infinitude, and is not a Lean submission.** It gives an integer-only replacement for the analytic half of an [archived finite certificate](https://github.com/eliottcassidy2000/math/commit/4b39a36a90f82b5b0237f09f8ff9d549ff731cf4), for D=1,225,041=3·408347 in the fixed-107 Mordell descent. The two prime factors are distinct (trial division suffices) and D≡1 mod 4. In the arithmetic study we use the ordinary, not narrow, class number.

The seminar's recent modular-board cycle censuses prompt a useful separate question here: enumerate *all* reduced ideals first, then prove that the orbit through the identity exhausts them, instead of deducing the quotient count by a regulator and an L-value.

## Exact orbit criterion

For a positive odd fundamental discriminant D, let m=floor(sqrt(D)). Enumerate integer pairs (a,P) with
```
a > 0,     0 < P ≤ m,     P odd,      4a | (D−P²),
m+1−P ≤ 2a ≤ m+P.
```
They give exactly the reduced quadratic irrationals of discriminant D by α=(P+sqrt(D))/(2a). Indeed α>1 and −1<α'<0 are exactly sqrt(D)−P<2a<sqrt(D)+P together with 0<P<sqrt(D), and integrality gives the stated bounds. The defining polynomial has leading coefficient a, middle coefficient −P and constant (P²−D)/(4a); it is primitive because D is squarefree. In particular every enumerated state has a≤m.

For q=floor((P+m)/(2a)), the continued-fraction successor is
```
P' = 2a q − P,     a' = (D−P'²)/(4a).
```
The floor with m is exact: the discarded numerator increment is strictly between 0 and 1. Rationalizing 1/(α−q) proves the update; it preserves the state set. Reduced continued fractions are purely periodic, so this update is a permutation. The number of orbits is the ordinary class number. This is the classical reduced-ideal correspondence (see [Mollin's continued-fraction treatment](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/class-numbers-of-real-quadratic-fields-continued-fractions-reduced-ideals-primeproducing-quadratic-polynomials-and-quadratic-residue-covers/56D3F73B4EEA639C3B53B4063E0870F1)). For clarity, the ordinary convention follows by mapping α to the homothety class of the lattice Z+Zα: a complete quotient changes its basis and rescales by a field element without restrictions on signs. Conversely, two bases of homothetic lattices are related by a GL₂(Z) fractional transformation, hence share a continued-fraction tail by Serret's theorem. Two reduced irrationals sharing a tail lie on the same cycle. Any invertible ideal gives a lattice basis ratio with multiplier ring O_D and hence primitive quadratic discriminant D: for a primitive equation aX²−PX+c, the multiplier ring of Z+Zα is Z+Zaα (use gcd(a,P,c)=1). Iterating the ordinary continued fraction of a quadratic irrational reaches a reduced complete quotient, so every ideal class is seen.

## Replay

In the fixed-107 example m=1106. All 1408 reduced states lie on the single cycle through (1,1105). This counts ordinary ideal classes, not phases of an oriented/narrow cycle. For checks, D=21 has one cycle of length two; D=229 and D=257 have three cycles with lengths respectively (1,3,3) and (3,3,3). Two independent enumerations were used for these values: a rectangular pass over a and P, and division of (D−P²)/4. The following replay uses the divisor pass and exact small integer operations (the square-root floor is checked):
```js
function cycles(D) {
  const m = Math.floor(Math.sqrt(D));
  if (!(m*m < D && D < (m+1)*(m+1)) || D%4 !== 1) throw Error("D");
  const key = (a,P) => a + "," + P;
  const rows = new Map();
  for (let P=1; P<=m; P+=2) {
    const k = (D-P*P)/4;
    for (let x=1; x*x<=k; x++) if (k%x===0)
      for (const a of new Set([x,k/x]))
        if (m+1-P<=2*a && 2*a<=m+P) rows.set(key(a,P),[a,P]);
  }
  const lengths = [], visited = new Set();
  let principal = 0;
  for (const start of rows.keys()) {
    if (visited.has(start)) continue;
    let u=start, ell=0, containsPrincipal=false;
    do {
      if (!rows.has(u) || visited.has(u)) throw Error("not a cycle");
      visited.add(u);
      if (u===key(1,m%2===1?m:m-1)) containsPrincipal=true;
      const [a,P]=rows.get(u), q=Math.floor((P+m)/(2*a));
      const pp=2*a*q-P, aa=(D-pp*pp)/(4*a);
      u=key(aa,pp); ell++;
    } while (u!==start);
    lengths.push(ell);
    if (containsPrincipal) principal=ell;
  }
  return [rows.size,lengths.sort((a,b)=>a-b),principal];
}
function check(D, expected) {
  if (JSON.stringify(cycles(D))!==JSON.stringify(expected)) throw Error(D);
}
check(1225041,[1408,[1408],1408]);
check(21,[2,[2],2]);
check(229,[7,[1,3,3],1]);
check(257,[9,[3,3,3],3]);
```

## Proof lead

Write N(D) for the finite count from divisor enumeration and L(D) for the period of the principal irrational with a=1. The odd-discriminant infinitude subproblem becomes a concrete covering problem: find an unbounded sequence of squarefree D≡1 mod 4 with L(D)=N(D). Use the [ordinary genus restriction](https://www.math.snu.ac.kr/~dhbyeon/53_3odd_RJ.pdf) before searching: in the odd-discriminant subproblem only a prime D≡1 mod 4 or D=pq with distinct p,q≡3 mod 4 can qualify. Genus theory removes even torsion in these families but does not rule out odd class number greater than one, as the replay examples show.

A tractable intermediate test: fix p=3 and perform an exact census for eligible prime q, comparing total reduced states to the principal-cycle fraction; look for a parametrized mechanism covering every admissible divisor state, not just a large fundamental unit or a long principal period in isolation. The fixed-107 example is a concrete seed for that test. Nothing here yields an unbounded family, and no conclusion about the rank of the Mordell curve follows.
