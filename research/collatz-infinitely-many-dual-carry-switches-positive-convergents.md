# Infinitely many strict finite dual-carry switches at positive convergents
2026-12-27. Following the exact first-crossing dual carry optimizer and the independent r=977, k=1549 single-switch counterexample, prove infinitely many first-multiplier-crossing words where the latest word is not the product minimizer. This does not assert globally optimizing word has exactly one switch, nor ordinary Collatz convergence.

Reference: [sharp dual carry optimizer](https://github.com/eliottcassidy2000/math/commit/f6e27d6cbcd910a6f104fd2e2fdcfd77360efb9b), [first strict counterexample and reduced sweep](https://github.com/eliottcassidy2000/each-problem/commit/98a887c5432d49534980ba249cd4e0f98579be5c), [dual endpoints](https://github.com/eliottcassidy2000/each-problem/commit/ca8ece8dc2ebe7144258747c58d4bf751543ad34).

## 1. Exact single-lift criterion
β=log₂3, u_j={jβ}, x_j=2^{u_j}, A_r=Σ_{j<r}1/x_j, B_r=Σ_{j<r}x_j, D_r=B_r−2A_r=Σ f(u_j), f(u)=2^u−2·2^{-u}. These are the balanced forward/reverse carry factors of the latest word i_j=floor(jβ). Moving an eligible single odd mark back by one increments its debt by one; the factors become A_r−1/(2x_j), B_r+x_j. It strictly improves the product iff
D_r+x_j−2 A_r(x_j²−1)>0.
(Baseline product minus changed product equals this expression divided by 2x_j.) This is an exact strict inequality, so no rounding in carry products is needed.

## 2. Infinite construction
Take any positive continued-fraction convergent p/q to β, meaning qβ−p=ε with 0<ε<1/q. Infinitely many such convergents exist. Then for j<q, u_j={jp/q}+jε/q, with no wrap because jε/q<1/q and the rational phases are a permutation of the q-grid. f is increasing on [0,1]; hence D_q≥Σ_{s=0}^{q−1}f(s/q). Its integral is 0 and f(1)−f(0)=2. By the trapezoid rule with bounded second derivative, the grid sum tends to −1, with O(1/q) error. Therefore D_q≥−1−o(1).

Fix a positive integer R with D_R>2 (explicit interval proof below, R=396722). Put r=q+R. The additional R phases are u_j shifted positively by ε, j=0,...,R−1. For sufficiently large q none wrap (fixed finite prefix, phase j=0 is right-continuous), and their sum tends to D_R. Consequently D_r≥D_R−1−o(1). Equidistribution gives A_r/r→∫_0^1 2^{-u}du=1/(2 ln2), so A_r/q→1/(2 ln2) because R is fixed. Select mark j=q, whose phase is ε. Its position is p, previous position floor((q−1)β)=p−2 for sufficiently small ε because 1<β<2. Moving it to p−1 is eligible and preserves strict order and all first-crossing ballot inequalities (the next mark remains later). At x_q=2^ε,
2A_r(x_q²−1)=2qε(1+o(1))≤2+o(1).
Thus D_r+x_q−2A_r(x_q²−1)≥D_R−2−o(1)>0. This proves a strict improvement for every sufficiently large positive convergent denominator q, at odd count r=q+396722 and k=ceil(βr). The construction uses infinitely many literal first-crossing parity cylinders, but not any assertion about the distribution of ordinary Collatz orbits.

An upper bound on unknown future partial quotients is NOT required; we use only the universal qε<1. A stronger torus equidistribution calculation can improve the needed prefix margin to D_R>1, but is unnecessary.

## 3. Fully integer finite prefix certificate
Use scale S=2^100 and 128 terms of
ln((d+1)/(d−1))=2Σ_{k≥0}d^{−(2k+1)}/(2k+1)
for d=3 (ln2), d=2 (ln3). Sum lower fixed-point terms by integer flooring. Each of 128 truncations loses <1 scale unit and the omitted geometric tail loses <1, since 2^100 times the tail starting at 257th power of 2 is <1. The certified scaled intervals are
ln2 lower 878668439483319573618263538035, upper 878668439483319573618263538164;
ln3 lower 1392656527148238076282643469630, upper 1392656527148238076282643469759.
For every j=0,...,396721 compute floor(j lower_ln3 / upper_ln2) and floor(j upper_ln3 / lower_ln2). All agree, certifying floor(jβ). Propagate x_j=3^j/2^{floor(jβ)} by multiplying interval endpoints by 3 and dividing by 2^{delta}, rounding outward. Propagate f via monotonicity x−2/x; in scaled units the lower term is xlo−ceil(2 S²/xlo), upper is xhi−floor(2 S²/xhi). Sum. The exact result:
S=1267650600228229401496703205376;
D_R·S lies in [2785691231927438554697612985621, 2785691231927438554806875862558].
Width 109262876937 scale units, less than 9e−20 in real units. In particular D_R>2.1 (actual ~2.197522906884515). No approximate log phase is relied on. Exact executable-style pseudocode:

    S=2^100; N=128; R=396722
    L(d)=sum(floor(2*S/((2*t+1)*d^(2*t+1))) for t=0..127)
    l2=L(3); u2=l2+129; l3=L(2); u3=l3+129
    lo=hi=S; prev=0; dlo=dhi=0
    for j in 0..R-1:
        m=floor(j*l3/u2); assert m==floor(j*u3/l2)
        if j>0:
            z=2^(m-prev)
            lo=floor(3*lo/z); hi=ceil(3*hi/z)
        prev=m
        dlo+=lo-ceil(2*S*S/lo)
        dhi+=hi-floor(2*S*S/hi)
    assert 10*dlo>21*S

All arithmetic uses arbitrary-precision integers, and all interval assertions verified. The finite computation certifies only the fixed additive prefix, while the continued-fraction argument makes the infinite claim.

## 4. Archive connections
- [Antiperiodic rotation clock](https://github.com/eliottcassidy2000/math/commit/33943ac613bf3101eb1ff0483f1d973ac839ec52) and [Ostrowski exceptional ratios](https://github.com/eliottcassidy2000/math/commit/b7d165350276dde284231566178de36e151a4ae3): small positive phase return creates actual switch availability; the fixed prefix fixes the sign of the exact cost.
- [Ballot first carry collision](https://github.com/eliottcassidy2000/math/commit/80e791b631f7de2ade6bd8dee34d37a9e5a03654), [near-floor carry](https://github.com/eliottcassidy2000/math/commit/647737ccbdcc6d8757c8ba7e2dfc9408302686b4): exact mark and prefix constraint, not scalar Cauchy.
- [Critical unguarded carry location](https://github.com/eliottcassidy2000/math/commit/2c604e195a7ffc3f1e8b2421abe08932f97389f2): distributional carry vs deterministic first-crossing extremizer.

This settles infinitely many strict failures of the latest finite product strategy, while retaining its sharp asymptotic normalized constant. Open: exact chronology of switches and joint statistics under rare ballot conditioning; Collatz remains open.
