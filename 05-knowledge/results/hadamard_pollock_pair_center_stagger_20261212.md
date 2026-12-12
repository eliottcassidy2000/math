# A one-step stagger removes the common-center obstruction for five tetrahedral terms

Let T(n)=n(n+1)(n+2)/6 for n≥0. Compare two pairing charts for T(n1)+...+T(n5). This is a result about charts, not a proof of the tetrahedral Pollock conjecture.

## Common center: density zero for any fixed list of singleton offsets

The identity T(m+a)+T(m−a)=2T(m)+(m+1)a² gives the common-center chart

    N = 4T(m) + T(m+d) + (m+1)(a²+b²),
    |a|,|b|≤m, m+d≥0.

Writing D=m+1, reduction after multiplying by 6 gives

    D | 6N − (d−1)d(d+1).

For N in [X,2X] and |d|≤X^(1/3)/10, necessarily c X^(1/3) ≤ D ≤ C X^(1/3) for absolute constants: the sum includes four terms whose paired baselines equal 4T(m), and each of the five indices is at most max(2m,m+|d|). Also the shifted integer in the divisibility condition is positive and O(X). For each d the map from N to this integer is injective. Cover the indicated divisor interval by O(1) intervals of ratio two. [Ford's (y,2y] divisor estimate](https://arxiv.org/abs/math/0607473) gives, uniformly per d,

    O(X / [(log X)^delta (log log X)^(3/2)]),
    delta = 1 − (1+log log 2)/log 2.

Consequently any list of o((log X)^delta (log log X)^(3/2)) eligible offsets, even selected anew for each dyadic block, covers o(X) targets in the block. A fixed finite list has density zero. This is a genuine height obstruction that cannot be dismissed by checking more finite moduli. For each individual fixed d there are also infinitely many missed N=p+T(d−1), p prime (use the polynomial extension for negative d); then the required divisor of 6p cannot be of cube-root size.

## Adjacent centers: every residue, with singleton fixed

Keep the singleton at m but move the second pair one step, to m+1. The exact chart becomes

    N = B(D)+D a²+(D+1)b²,
    B(D) = D(D+1)(5D+1)/6,  |a|≤D−1, |b|≤D.

**Proposition.** This chart represents every residue modulo every positive integer M by nonnegative tetrahedral indices.

Proof. Split M=2^j Q with Q odd. On the even centers D=2t the baseline is B(2t)=t(2t+1)(10t+1)/3. Over the 2-adic integers this is a polynomial with odd derivative everywhere; it is the identity modulo 2, so unique binary lifting hits each desired residue modulo 2^j. Require a=b=0 modulo 2^j. Independently choose 2D+1=0 modulo Q and join both specifications for D by CRT (the first fixes D modulo 2^(j+1)). Add multiples of 2^(j+1)Q to D to make D>M+1, then compute v=N−B(D) modulo Q. The form modulo Q is D(a²−b²), with 2D=-1 a unit. Choose a−b=1 and a+b=−2v modulo Q. Solve these and the two dyadic conditions by CRT and take 0≤a,b<M. These meet the physical index bounds. Modulus Q=1 needs no odd condition. ∎

The construction was additionally checked for all 20,100 residues across moduli 1 through 200. More important than that finite check: the split law works on every odd modulus, while the baseline, not the quadratic terms, carries the dyadic lift. This separates the roles without adding a sixth summand.

## Source from the target at absolute height

For a prescribed N and a candidate D, set v=N−B(D). All representations in this staggered chart are found by selecting b from the bounded quadratic roots b²≡v (mod D), then checking whether (v−(D+1)b²)/D is a nonnegative square with root ≤D−1. Only D of order N^(1/3) need be searched. The CRT construction does not force its selected center into that height band. The remaining exact question is whether this chart, or a controlled collection of additional center separations, supplies the required bounded roots there.

Inspiration: [the published icosahedral/dodecahedral work](https://doi.org/10.1093/imrn/rnaf180), [Gauss's three-way index](https://github.com/eliottcassidy2000/each-problem/blob/main/routes/gauss-triangulation.md), and the marked gluing principle: in the common-center chart both responses have coefficient D; staggering one replaces this repeated direction by coprime coefficients D and D+1. The change is geometric (one pair moves), not a relabeling of the same residues.
