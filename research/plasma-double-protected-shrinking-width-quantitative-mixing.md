# Quantitative shrinking-width mixing from the exact independent swap bank

This refines [double-protected thin-strip word counts](https://github.com/eliottcassidy2000/math/commit/25ca6ed5f3882940ddf261c21e1b6136df261cf2) and the peer [fixed-width >1 continued-fraction bridge](https://github.com/eliottcassidy2000/each-problem/commit/e49e3c66c47bebe0eef8315d4f56f5e750b6b15e). In the thin independent-switch regime, no endpoint steering, worst-case inter-chunk conditioning, or uniform positive-width margin is necessary. There is an explicit moving-width rate.

Let λ=log_2 3, 0<η={λk}<2−λ, n=floor(λk)−1, δ=1+η, and n≥k. Under both full slope-wall conditions, the uniform positive gap word consists exactly of independent fair bits indexed by
    E={1≤j<k: {λj}≤η},
one fixed shortening at the last gap, and the deterministic mechanical base. The two normalized numerator reads, omitting their constant terms, are A=Σ z_i, B=Σ z_i^{-1}, where z_i=2^G_i/3^i. At an eligible site j, write Z_j=2^floor(λj)/3^j. Flipping the free bit changes (A,B) by w_j=(-Z_j/2,Z_j^{-1}), over any M coprime to 6. On a ray divisor M|2^n−3^k the reciprocal read is the actual reversed-forward normalized numerator. For a general M it is a named reciprocal read.

**Theorem.** Take consecutive convergents b/q,a/Q of λ, Q the first denominator at least 24/η. If Q≤k/4, for all M coprime to 6, the maximum pointwise error from uniform on (Z/M)^2 is at most
    exp(−k η/(18 M²)).
In particular this gives uniform shrinking-width joint mixing whenever this explicit continued-fraction window condition holds and kη/M²→∞. It is a sufficient criterion, not asserted necessary.

Proof. Both |λq−b| and |λQ−a| are less than 1/Q≤η/24. For any integer i with 1≤i<k−Q and fractional phase in I=[η/3,2η/3], all three indices i,i+q,i+Q are eligible. Moreover their respective Z ratios to the first are exactly 2^b/3^q and 2^a/3^Q since the fractional positions do not wrap. The two minors of w_i with the displaced vectors are units times 2^(2b)−3^(2q), 2^(2a)−3^(2Q). These integers have gcd 1: they are coprime to 6, and any common prime divisor would give 4^b=9^q, 4^a=9^Q, hence 4=9=1 by the unimodular exponent matrix. Thus every nontrivial character mod M has at least one nonzero projection in each such triple, even for composite M or imprimitive characters.

To count the triples, take full blocks of Q consecutive i in [1,k−Q−1]. The Q-phase grid at a convergent differs in circular distance by less than 1/Q from an equally spaced grid, whatever the starting phase. The number in I is at least Qη/3−3 ≥ Qη/6 since Qη≥24. With k≥4Q there are at least k/(2Q) complete blocks, hence at least kη/12 triples. Each site occurs in at most three of them. There are therefore ≥kη/36 distinct active independent bits for any character. For a nonzero character projection, modulus of its fair-bit characteristic factor is ≤cos(π/M)≤exp(−2/M²) (M≥5; M=1 trivial). All other factors have modulus ≤1. Multiplying, and using normalized Fourier inversion, proves the stated pointwise bound.

This is stronger than a fixed-margin theorem in its stated regime, and is complementary to the exact Smith/gcd support test: rank alone does not guarantee rate, whereas a named set of repeatedly present unimodular returns gives rate. Record-low η yields a singleton word, so cannot satisfy the adequate-return-bank criterion. The exact threshold for every moving width is not claimed.

## Exact replay

For twelve sample k with the required Q, literal integer comparisons verify each named triple is eligible and the claimed ratios exact, and count the actual triple bank. The table:
    k     q    Q    T
    1303  53   306  69
    1705  53   306  169
    2108  53   306  60
    2510  53   306  189
    2912  53   306  358
    3315  53   306  149
    3717  53   306  349
    4120  306  665  55
    4522  53   306  278
    4924  53   306  549
    5327  53   306  161
    5729  53   306  448

```python
from math import gcd
P=[3**i for i in range(5730)]
f=[x.bit_length()-1 for x in P]
rows=[(1303,53,306,69),(1705,53,306,169),(2108,53,306,60),
 (2510,53,306,189),(2912,53,306,358),(3315,53,306,149),
 (3717,53,306,349),(4120,306,665,55),(4522,53,306,278),
 (4924,53,306,549),(5327,53,306,161),(5729,53,306,448)]
for k,q,Q,T in rows:
 b,a={53:84,306:485}[q],{306:485,665:1054}[Q]
 assert abs(a*q-b*Q)==1
 assert gcd(2**(2*a)-3**(2*Q),2**(2*b)-3**(2*q))==1
 assert 3*P[k]<4*2**f[k] and 4*Q<=k
 assert P[k]**Q>=2**(Q*f[k]+24)
 count=0
 for i in range(1,k-Q):
  if P[i]**3*2**f[k]<P[k]*2**(3*f[i]):continue
  if P[i]**3*2**(2*f[k])>P[k]**2*2**(3*f[i]):continue
  for j in (i,i+q,i+Q):
   assert P[j]*2**f[k]<=P[k]*2**f[j]
  assert f[i+q]-f[i]==b and f[i+Q]-f[i]==a
  count+=1
 assert count==T
 assert P[k]**k<=2**(f[k]*k+12*T)
```

## Archive crosswalk

- [Path versus cyclic recurrence](https://github.com/eliottcassidy2000/math/commit/b84afeba39c2e1176522ec348463ce1393e2ee13) retains named displacement rather than all cyclic copies.
- [Finite period logarithms](https://github.com/eliottcassidy2000/math/commit/58ef3967b451589ea4ab9e1d5140b5dbc6099114) and [conditional phase precision](https://github.com/eliottcassidy2000/math/blob/becc5d67c3f551295be138a9ccf7aae6c23b1e46/research/erdos25_conditional_phase_precision_logarithmic_cutoff_20261213.md) motivate a finite convergence-window criterion rather than fixed-phase asymptotics.
- [Fixed-time numerator mixing](https://github.com/eliottcassidy2000/each-problem/commit/9bb465fa96c03208f88dcfac33435ea1b434755d) is a different population; this proof uses the exact finite double-protected product. [Singular paired numerator lifts](https://github.com/eliottcassidy2000/math/commit/10d892139af6cdf936ae5b35fbcad7489f469dbe) concern free high digits, not slope-wall selection.
- None of these free-word or phase statements implies an actual positive closed cycle or the convergence of a specified orbit.
