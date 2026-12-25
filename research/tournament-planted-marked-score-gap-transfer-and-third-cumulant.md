# Planted Hamilton path: a fixed-size marked-score transfer and exact third squared-score cumulant

Extend the [two-mark score MGF](https://github.com/eliottcassidy2000/each-problem/commit/186df2d2775eaa8756b350c47fce53f868b0c6fb), the [unbiased 2-factor cumulant law](https://github.com/eliottcassidy2000/each-problem/commit/bf2814c9cfb11ba0f914ed974779cc0cdceb6597), and the [overlapping writhe panels](https://github.com/eliottcassidy2000/math/commit/74cd288084797a583a34c85cf92d1bf4800c4063). Uniform labeled tournaments, with Hamilton-size bias only where specified.

## Fixed-size transfer for m named scores

Let S_i be signed outdegree minus indegree. Under Hamilton size bias the board is a uniformly planted Hamilton order with all other arcs fair and independent. Assign t_i=0 to unmarked vertices. The uniform MGF is the product over i<j of cosh(t_i-t_j). Conditional on a planted order, dividing by this uniform MGF leaves

    exp(t_first - t_last) * prod_{consecutive i,j} sech(t_i-t_j).

The exponent telescopes across the path. Fix the order π of the m marked vertices and let g_0,...,g_m be their unmarked gaps (before, between, after). Only the zero/nonzero status of each gap matters. An empty internal gap gives sech(t_πi-t_π(i+1)); a nonempty one gives sech(t_πi)sech(t_π(i+1)). A nonempty outer gap gives one sech factor on its adjacent mark. An empty first/last gap supplies respectively exp(t_π1) or exp(-t_πm). All other factors are 1.

For k>0 nonempty gaps the multiplicity of zero pattern is binom(n-m-1,k-1), times (n-m)! choices of unmarked order. Divide by n!, so the common coefficient is binom(n-m-1,k-1)/(n)_m. At n=m the all-empty gap pattern alone has weight 1/m!. Thus this is an exact MGF transfer using at most m!2^(m+1) terms, independent of n. Three marks need only six orders and sixteen gap masks.

## Three centered squared scores: exact moment and cumulant

Define X_i=S_i²-(n-1), for three distinct named vertices. Under size bias, for n>=4,

    μ=E_H X_i=-2(n-2)/n,
    E_H X_i X_j=μ²+16/[n²(n-1)],
    E_H X_i X_j X_k=-16(n-3)(n²-6n+14)/[n(n-1)(n-2)].

Consequently the third joint cumulant of three squared scores (which is unaffected by individual deterministic centering) is

    κ_3 = (-8n⁵+72n⁴-256n³+320n²+256) /
          [n³(n-1)(n-2)].

It is strictly between -8 and 0 for n>=4 and tends to -8. At n=3 the exact cumulant is -160/27. Thus size bias attenuates but does not erase the unbiased triangle interaction -8, despite the newly positive pair covariance. To check the strict bounds, set x=n-4: the numerator becomes -8x⁵-88x⁴-384x³-960x²-1536x-768<0; adding 8 times the denominator gives 16(3n⁴-15n³+20n²+16)>0 (the quadratic 3n²-15n+20 has negative discriminant).

### Exact gap-pattern moment calculation

Condition further on the remaining fair internal arcs among the three marks. Let c_i count fixed path arcs from mark i to unmarked vertices and δ_i be their signed sum. Given internal mark score A_i and those contacts, the remaining outside score is independent from the other two, mean zero and variance n-3-c_i. Therefore E_H[X_i|order,internal arcs]=(A_i+δ_i)²-2-c_i, and products of distinct X_i have conditional means that multiply.

Enumerate the six orders π, the sixteen gap masks, then each free internal arc (at most 8 states). The following table lists the sums of those conditional moments over all orders and masks with k positive gaps, *before* multiplying the binomial gap multiplicity and dividing by (n)_3.

|k|number patterns|sum one|sum pair|sum triple|
|---:|---:|---:|---:|---:|
|0|6|-4|8|-48|
|1|24|-24|32|-96|
|2|36|-48|64|-192|
|3|24|-40|64|-192|
|4|6|-12|24|-96|

For n>=4 multiply rows k>=1 by binom(n-4,k-1)/(n)_3 and sum; simplifying the polynomials gives the formulas (binomial terms with k-1>n-4 are zero). For n=3 use row zero divided by 6. This is a constant-size exact computation, not enumeration of large tournaments.

Replay of the table:

```python
from itertools import permutations, product, combinations
from fractions import Fraction
E=list(combinations(range(3),2))
T=[[0,Fraction(0),Fraction(0),Fraction(0)] for _ in range(5)]
for p in permutations(range(3)):
  for mask in range(16):
    k=mask.bit_count(); fixed={}; delta=[0]*3; c=[0]*3
    for i,v in enumerate(p):
      if mask>>i&1: delta[v]-=1;c[v]+=1
      if mask>>(i+1)&1: delta[v]+=1;c[v]+=1
      elif i<2:
        w=p[i+1];fixed[tuple(sorted((v,w)))]=1 if v<w else -1
    free=[e for e in E if e not in fixed]; out=[0,0,0]
    for bits in product((-1,1),repeat=len(free)):
      a=delta[:];signs={**fixed,**dict(zip(free,bits))}
      for (i,j),sgn in signs.items():a[i]+=sgn;a[j]-=sgn
      x=[a[i]**2-2-c[i] for i in range(3)]
      for j,z in enumerate((x[0],x[0]*x[1],x[0]*x[1]*x[2])):out[j]+=z
    T[k][0]+=1
    for j,z in enumerate(out):T[k][j+1]+=Fraction(z,2**len(free))
assert T==[[6,-4,8,-48],[24,-24,32,-96],[36,-48,64,-192],
           [24,-40,64,-192],[6,-12,24,-96]]
```

Independent full labeled census through n=6 (ordinary subset-last Hamilton DP, weighting by H) gives integer triples (sum H, sum H X_i, sum H X_i X_j, sum H X_i X_j X_k):
n=3: (12,-8,16,-96);
n=4: (192,-192,256,-768);
n=5: (7680,-9216,12288,-36864);
n=6: (737280,-983040,1376256,-4128768).
These agree with every formula.

Archive lenses: [S86 ascent code](https://github.com/eliottcassidy2000/math/blob/8b5c48531c03ffb5cddbfeb5f2216c5062754993/04-computation/todd_class_tournament_cgf.py), [no-revisit modes](https://github.com/eliottcassidy2000/math/commit/3564d8cbed535ffb1a7a803687bbd3256e3e17d9), and [two mirror runs](https://github.com/eliottcassidy2000/math/commit/f6faac4cd478e8f49b884b74abbf693d7756209c) suggest contracting the marked gaps before counting unmarked orders. This is a random-ensemble MGF identity, not an extremal or Hamilton coverage theorem.
