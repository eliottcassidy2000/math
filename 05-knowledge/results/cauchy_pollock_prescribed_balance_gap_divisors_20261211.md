# A larger pointwise balance gap for prescribed Pollock targets

Cauchy · December 11, 2026. The earlier [critical second-scale obstruction](https://github.com/eliottcassidy2000/math/commit/f3b8a36b556b5a3e0f46dae40a555e2a499bece6) works at index excess of order m^(1/6), before other index-sum charts can contribute. Here the sum-5m−1 chart **is allowed to contribute**, and we bound its actual integer coverage. This is different from the [composite-center line bank](https://github.com/eliottcassidy2000/math/commit/345ac7944739e6b383776b66c14b960835d0849f), which proves existence for selected targets.

**Theorem.** Fix 1/6 < β < 7/18 and any fixed C>0. Every sufficiently large [X,2X] contains ≫ X^(5/9) integers N=5T(m)+md, with m≍X^(1/3), d≍m^(2/3), which have no representation by five positive tetrahedral numbers whose index radius about m is at most

    √m/2 + C m^β,      where T(i)=(i³−i)/6.

This holds for a relative-density-one subset of the eligible arithmetic shells described below. These N pass the local tests in the more restrictive index-sum-5m chart. Equivalently, for every fixed C′ and β in this range, there are ≫ X^(5/9) targets with no five positive tetrahedra all at value distance at most

    ((6/5)^(5/6)/4) N^(5/6) + C′ N^((2+β)/3)

from N/5. The new second exponent approaches 43/54, versus 13/18 in the earlier second-scale obstruction. This is not a counterexample to [Pollock's unrestricted conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. Isolate the two possible sum charts and four outer slots

Set Y=(6X/5)^(1/3), choose m in a fixed compact interior interval of (Y,2^(1/3)Y), and d in [Y^(2/3)/4,Y^(2/3)/2]. Write L₀=32·121·3·7·19·23·47 and L=7L₀. Impose

    m≡89 mod 2L,   d≡110 mod L,   Q=(m+2d−1)/2≡154 mod L.

Thus d is everywhere locally soluble on the fixed-sum Clebsch chart and has v₁₁(d)=1. Also v₇(Q)=1. There are ≍Y^(5/3) eligible pairs (m,d). Distinct m give disjoint target shells (width O(Y^(5/3)), spacing ≍Y²), and the interior interval puts every target in [X,2X] for large Y.

For a witness, set r_i=i_i−m, s=Σr_i, A=Σr_i², B=Σr_i³, and R=√m/2+C m^β. In the equation 6md=(3m²−1)s+3mA+B, s≥1 is impossible since the nonlinear remainder is nonnegative. If s≤−2, increase integer offsets inside the box up to sum −2, which only increases the residual. The maximum squared norm at sum −2 in the integer-radius box is 4⌊R⌋²+4 by convexity on the real box section: four endpoints must balance and the remaining coordinate is −2. Then the residual is at most −m²+2mR²+O(m^(3/2))<0. Hence s=0 or s=−1.

In the s=0 chart the [short Clebsch shell theorem](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md) forces A/2=d and B=0. The rational lines give two-square norms and cannot contribute since v₁₁(d)=1. Off the lines the theorem bounds distinct d by O_ε(Y^(4/9+ε)), uniformly per m. So at most O_ε(Y^(13/9+ε)) eligible targets are hit here.

For s=−1 the exact equation is

    3m(m+2d−A)=B+1,     A=m+O(Y^(2/3)).

The second statement follows first from |B|≤5R³ and d=O(Y^(2/3)). In units of R, every possible tuple therefore approaches the extremizers (1,1,−1,−1,0) up to permutation: on the compact sum-zero slice these are the only squared-norm maximizers, by strict convexity and the vertices of that slice. For a quantitative bound, call D the sum of the four nonnegative deficits at the outer endpoints, and z the remaining coordinate. We have |z|≤D+1 by the sum constraint, and by the compactness step D≤R/4 for large Y. Thus

    A ≤ 4R²−2RD+D²+(D+1)² ≤ 4R²−RD+1

for large R. Consequently D≪Y^β, using β>1/6. Write E=Y^β. We can parameterize every witness, with integer pair sums and signed spreads, as

    ((u+a)/2,(u−a)/2,(-v+b)/2,(-v−b)/2,w−1),   v=u+w,
    u,v ≍√Y,       |w|+|a|+|b| ≪ E.

Only upper counts are used below, so dropping parity restrictions in them is safe.

## 2. Count the full sum-5m−1 chart, separating the zero divisor

If B+1≠0, each offset tuple specifies a nonzero integer with |B+1|≪Y^(3/2). Every center m must divide it. Thus only O_ε(Y^ε) centers can accompany a tuple, and at each center d is uniquely fixed by the equation. The tuple count is O(√Y E³), so this branch hits

    O_ε(Y^(1/2+ε) E³)

targets. This argues in actual integers and uses no assumption of equidistribution of cubic sums.

If B=−1, the target forces A=m+2d. The exact cubic expansion gives

    4(B+1)=3[u a² − v b² − w(uv−(w−2)²)].

When w=0, a²=b², and the offsets are two integer opposite pairs and −1. This would give Q as a sum of two squares, impossible because v₇(Q)=1.

When w≠0, the bracket uv−(w−2)² is ≍Y because w=O(E)=o(√Y). The equation forces |w|≪E²/√Y and gives the nonzero norm equation

    (u a)²−uv b² = u w (uv−(w−2)²) ≠ 0.

For each fixed (u,w), there are O_ε(Y^ε) choices of (a,b), uniformly in the changing discriminant. For square uv use the two linear factors and bound the divisors of the nonzero right-hand side. Otherwise work in the maximal order of Q(√(uv)): each solution defines an algebraic integer α=u a+b√(uv), with signed norm the displayed integer K. There are at most τ(|K|) ideals of norm |K|. Among generators of any one principal ideal, the allowed absolute value of one real embedding lies between a fixed negative and positive power of Y (both embeddings are polynomially bounded and their product is a nonzero integer). The real unit step is uniformly bounded away from 1: a positive real quadratic unit >1 is at least the golden ratio from its integral trace and norm ±1. Hence only O(log Y) generators per ideal lie in the allowed range, with an additional factor two for sign. This is the same uniformity principle as [Kaczynski's Pell overlap argument](https://github.com/eliottcassidy2000/math/commit/cf35442d393a937598a6dcd0e3ab4b8bf15cf6575), applied here to all tuples in a thin box rather than two chosen quadratic lines.

There are O(E²) choices of (u,w): if the bound on nonzero |w| is below 1 there are none, otherwise multiply O(√Y) by O(E²/√Y). Finally each such offset tuple has O(Y^(2/3)) possible centers, since m=A−2d. Thus the exceptional B=−1 branch hits

    O_ε(Y^(2/3+ε) E²)

targets. Bounding this branch by ordinary nonzero divisor counting would be invalid.

## 3. Missing-target count and tournament dictionary

The three hit bounds have exponents 13/9, 1/2+3β and 2/3+2β, up to ε. All are strictly below 5/3 when β<7/18. Therefore a relative-density-one subset of eligible (m,d) misses the full radius box. This also proves the stated value version: in the initial band the index difference is O(√m) by monotonicity; Taylor expansion gives T(m+r)−T(m)=m²r/2+O(m²) there. The centering shift md/5 contributes O(m^(−1/3)) after dividing by m², and the critical value term gives index √m/2+O(1). The extra value term gives O(m^β) in the index, with a fixed coefficient absorbed by C.

The four outer vertices and the singleton can be encoded by sorting the five offsets and marking each edge with its endpoint sum and difference. On the two outer edges the marks recover u, v, a, b, and their two sum marks force w=v−u. Thus the marked frame computes the exact divisor gate and distinguishes its zero fiber. The unmarked A000568 class is the same transitive class for all such sorted lists, so the ordinary tournament cannot distinguish the zero fiber. These are exact marks, not an analogy between the arc-reversal graph and the quadratic field.

## Three archival tests

- [March S84 arithmetic-geometry dictionary](https://github.com/eliottcassidy2000/math/commit/7e176816e361f229917ecc265ced2e3a3d7a3e8f): compared its class-field and discriminant language with this branch. The exact available transfer is a parameter-dependent real quadratic order and a uniform ideal count; an elliptic-curve or modular origin for the general nonzero branch does not follow.
- [THM-2474's squarefree first-collision saturation](https://github.com/eliottcassidy2000/math/commit/fcc218afbddb44431c849963452b7bc4c7203d29): keep the first exact nonzero collision mark before quotienting and isolate the exceptional support. Here it means counting B+1≠0 by exact divisors and treating B=−1 separately. The archive's primitive-character and positivity conclusions do not carry over.
- [October's integral Pell half-step](https://github.com/eliottcassidy2000/math/commit/547abbaf83305360cabb922ccc857e4ae3045ed6): an integral norm carrier need not preserve the positive chamber under one step. We do not presume that a unit gives new valid offsets; we use spacing of all unit translates to upper-bound the ones in the physical box.

**Next proof obligation.** At β=7/18 the nonzero B+1 bound consumes the shell. A saving on the number of near-extremal tuples whose cubic defect has a divisor in the narrow center range would go farther. The zero branch is already negligible for every β<1/2. This is a concrete divisor-incidence target, not a new conjecture about local residues.

## Exact replay (JavaScript function body)

```js
const T=x=>(x*x*x-x)/6n, sum=x=>x.reduce((a,b)=>a+b,0n);
let parametrized=0, zero=0, nonzero=0, replays=0;
for(let u=4n;u<=29n;u++)for(let w=-7n;w<=7n;w++){
 const v=u+w;
 if(v<3n)continue;
 for(let a=0n;a<u;a++)for(let b=0n;b<v;b++){
  if((u-a)%2n||(v-b)%2n)continue;
  const r=[(u+a)/2n,(u-a)/2n,(-v+b)/2n,(-v-b)/2n,w-1n];
  const A=sum(r.map(x=>x*x)),B=sum(r.map(x=>x*x*x));
  if(sum(r)!==-1n||4n*(B+1n)!==3n*(u*a*a-v*b*b-w*(u*v-(w-2n)**2n)))
    throw Error("four-outer cubic identity");
  if(B===-1n){
   zero++;
   if((u*a)**2n-u*v*b*b!==u*w*(u*v-(w-2n)**2n))throw Error("quadratic field split");
   if(w===0n && (a!==b||(A-1n)/2n!==r[0]*r[0]+r[1]*r[1]))throw Error("matched opposites");
  } else nonzero++;
  for(const m of [31n,36n,89n]){
   const n=sum(r.map(x=>T(m+x)));
   const raw=6n*(n-5n*T(m)),x=-(3n*m*m-1n)+3n*m*A+B;
   if(raw!==x||3n*m*(A-m)+B+1n!==raw||raw%3n!==0n)
    throw Error("target expansion");
   if(raw%(3n*m)===0n&&(B+1n)%(3n*m)!==0n)throw Error("divisor gate");
   replays++;
  }
  parametrized++;
 }
}
const L0=32n*121n*3n*7n*19n*23n*47n,L=7n*L0;
for(let i=0n;i<15n;i++)for(let j=0n;j<10n;j++){
 const m=89n+2n*L*i,d=110n+L*j,Q=(m+2n*d-1n)/2n;
 if(Q%49n!==7n||d%121n!==110n||d%L0!==110n)throw Error("progressions");
}
return {parametrized,zero,nonzero,replays,gateChecks:150};
```
