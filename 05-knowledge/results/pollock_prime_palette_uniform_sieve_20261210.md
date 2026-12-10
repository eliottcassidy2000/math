# A prime-target Pollock palette needs at least X^(1/3)/log log X center ratios

The [fixed-palette obstruction](pollock_proportional_center_sieve_cauchy_20261210.md) rules out finitely many ratios in the two-pair-plus-singleton model for five tetrahedra. Here is a uniform quantitative strengthening: if a palette is to cover all primes in (X,2X], it needs

    ≫ X^(1/3) / log log X

distinct primitive center ratios, even if the palette is rebuilt at each height. In fact one ratio covers O(X^(2/3) log log X/log X) primes there, with an absolute implied constant. No estimate in this note gives a pointwise representation.

There is no obstruction inherent in using two pairs *without* restricting ratios: any five integer indices can be partitioned into two same-parity pairs and a singleton (inspect parity multiplicities 5+0, 4+1 and 3+2). So unrestricted integer centers in this formulation do not narrow the original Pollock target. The result is about the number of different center ratios an ansatz must genuinely use.

## Normalize and discard only the truly bad primes

Use T(x)=(x³−x)/6 for x≥1. For center tuple (a,b,c), its paired radii satisfy

    N=K+a u²+b v²,
    K=2T(a)+2T(b)+T(c),
    0≤u<a, 0≤v<b.

If N is prime in (X,2X], then gcd(a,b,c)|6N. For X large the gcd cannot be a multiple of N, since already T(c) would exceed N. Thus the gcd lies among 1,2,3,6. A primitive ratio consequently contributes at most four center tuples. Whenever a tuple can contribute, a,b,c=O(X^(1/3)) from the baseline, 0<K≤2X, and K=0 may safely be omitted (all centers would be 1, giving no prime). Write P=X^(1/3) and M=2abK, which is a positive integer polynomially bounded in X.

Sieve the pair rectangle by primes p∤M. The form a u²+b v²=−K has, over F_p, exactly

    ρ(p)=p−χ_p(−ab)

solutions, since the quadratic form is nondegenerate and −K≠0. In the split case factor into two lines and there are p−1 solutions; in the nonsplit case it is a scalar norm form from F_(p²) and there are p+1. Thus the uniform dimension-one main term does not rely on any fixed-discriminant binary-form theorem. For squarefree d built out of these primes let ρ(d)=∏_(p|d)ρ(p). By the CRT and the counts of occurrences of each residue on an interval,

    #{(u,v):d|N} = ab·ρ(d)/d² + R_d,
    |R_d| ≪ ρ(d)(P/d+1) ≪_ε d^ε(P+d).

It is fine to sieve the full rectangle and not just the part with N in (X,2X], since this is an upper bound.

## Elementary uniform denominator bound in the Selberg sieve

Use the [Selberg upper-bound sieve with its explicit denominator and remainder](https://people.math.harvard.edu/~elkies/M229.22/sieve.pdf#page=2), with sieving primes p≤z, p∤M and parameter z=P^(1/10). For d≤z these primes include every prime dividing a squarefree d coprime to M. Put α(p)=ρ(p)/p². The denominator's summand is ∏_(p|d) α(p)/(1−α(p)) and is uniformly ≫1/d: for the worse sign ρ=p−1, the factor is p^(-1)(1−1/(p²−p+1)), whose correction has positive infinite product. Thus the denominator is bounded below by a constant times

    Σ_(d≤z, d squarefree, gcd(d,M)=1) 1/d.

To estimate this uniformly, write any integer n=a b² c, where a is squarefree and coprime to M, b coprime to M, and all primes of c divide M. This decomposition is unique by splitting prime exponents into parity off the bad prime set. Relax the bounds on b,c. The harmonic sum up to z is at most the last display times ζ(2) M/φ(M). Hence the denominator is ≫ (φ(M)/M) log z. The total sieve remainder is O_ε(P z^(2+ε)+z^(4+ε)), using the above estimate and the weight 3^ω(d) from Selberg, and is negligible compared to P²/log P.

All prime targets (X,2X] are larger than the sieving primes. It follows that a fixed tuple contributes at most

    O(P² M/[φ(M) log P]) = O(P² log log X/log X)

such radius pairs, hence no more distinct primes. In the last step use the uniform elementary estimate M/φ(M)≪log log(M+3): primes up to log M cost O(log log M) by Mertens, and the sum of reciprocals of the remaining prime divisors is O(1/log log M) since their product divides M. Bounded M can be included by changing constants. Sum over the at most four tuples for a ratio, then over the palette. The prime number theorem gives ≍X/log X target primes, proving the lower bound.

The exact quantitative step is the uniform denominator estimate. Using a fixed-discriminant Bernays constant as if it were uniform over the growing palette would not justify the bound.

## Weighted refinement for narrow rectangles

The contemporaneous [unsieved counting argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796905747274549) also asks whether one center is small. To retain that feature in the sieve, set m=min(a,b), and choose z=m^(1/10) when m is large. The remainder bound now uses a+b in place of P, from the rectangular count. It is negligible compared with ab/log m because z^(2+ε) is a small power of m. For bounded m use the trivial rectangle bound. The prime count for one tuple is therefore

    O(ab (M/φ(M))/log(2+m)).

In particular any palette covering a fixed positive proportion of primes in (X,2X] satisfies the weighted necessity

    Σ_(usable ratios)  AB/log(2+min(A,B)) ≫ X/(log X · log log X).

Since g takes only the four bounded values, this passes from tuples to primitive ratios with absolute constants (and the proportional coverage fraction). If min(A,B)≤H always, while the other center is O(P), then monotonicity of H/log(2+H) forces at least

    ≫ X^(2/3) log(2+H) / (H log X log log X)

ratios. For H≥X^ε this is a log/log-log improvement over the unsieved bound in that range. When H is very small, one may take the stronger of this bound and the trivial rectangle-count version.

The local formula can be replayed without prime-value estimates:

~~~js
for(const p of [5,7,11,13,17,19]){
  const mod=x=>(x%p+p)%p, sq=new Set(Array.from({length:p-1},(_,i)=>mod((i+1)**2)));
  const chi=x=>mod(x)===0?0:sq.has(mod(x))?1:-1;
  for(const [a,b,K] of [[1,1,1],[2,3,4],[4,3,2],[1,4,3],[2,2,1]]){
    let c=0;
    for(let u=0;u<p;u++)for(let v=0;v<p;v++)c+=(mod(K+a*u*u+b*v*v)===0);
    if(c!==p-chi(-a*b))throw Error([p,a,b,K,c]);
  }
}
~~~

Three older controls informed the distinction between marks and counts:
- The [June analytic sieve packet atlas](../hypotheses/HYP-2982-lrc14-analytic-sieve-packet-weights.md) explicitly does not export a finite packet count as a prime theorem. Here the uniform Selberg denominator supplies the analytic input.
- The [March large-sieve and cluster computation](../../04-computation/large_sieve_cluster.py) is an example of testing the weighted extremal quantity rather than just its support. The palette must pay the whole weighted rectangle sum, not merely reach a sufficiently large center.
- The [address-coordinate derivative repair](../../04-computation/address_coordinate_derivative_repair_s665.py) preserves a missing marked coordinate when scalars collide. Here the discarded bad-prime set M must be carried along with the total radius-pair count.
