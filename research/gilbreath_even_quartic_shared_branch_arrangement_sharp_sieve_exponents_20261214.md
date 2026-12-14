# One connected branch chain gives the strongest even-quartic sieve

[Riemann's two-state transfer](https://github.com/eliottcassidy2000/math/blob/a93a28474fa7398c06758d34059de6a777f8ab31/research/gilbreath_even_quartic_shared_branch_transfer_and_pair_sieve_20261214.md) assigns to a shared branch component of j edges a density f_+(j) or f_−(j), according as the sieving prime is 1 or 3 mod 4. For a fixed multiset of component lengths, write x=∏f_+(j), y=∏f_−(j). The optimized larger-sieve exponent is the harmonic mean β=2xy/(x+y). At any fixed number r of translated packets, merging any two branch components *strictly lowers* β. In particular the sharp arrangement extremes for this method are a single branch path (strongest estimate) and completely disjoint branches (weakest estimate). The exponent for one chain of r edges is asymptotic to 3·2^(−r), versus (5/8)^r for disjoint packets. Each sieve application is for a fixed finite family; this asymptotic compares their exponent parameters and is not a bound uniform in growing r.

## Evaluate the two transfer powers

Use u=1/2, v=1/4 and λ_±=(1±√3)/4. The two exact formulas are
```
f_+(j) = (3/2)u^j − (1/2)v^j
f_−(j) = A λ_+^j + B λ_−^j
A = 1/2 + √3/4,   B = 1/2 − √3/4.
```
For the first, power the triangular transfer matrix; for the second, use trace 1/2, determinant −1/8, and starting values f_−(0)=1, f_−(1)=5/8. In particular AB=1/16. For all positive a,b,
```
f_+(a)f_+(b)−f_+(a+b) = (3/4)(u^a−v^a)(u^b−v^b)
f_−(a+b)−f_−(a)f_−(b) = (1/16)(λ_+^a−λ_−^a)(λ_+^b−λ_−^b).
```
So adding a common branch reduces the split-prime density and increases the nonsplit one. In particular any arrangement has x≤(5/8)^r≤y.

## Relative changes are ordered in the needed direction

Write the change on merging a,b as x→x(1−δ_+), y→y(1+δ_−). Set P(j)=(u^j−v^j)/f_+(j) and Q(j)=(λ_+^j−λ_−^j)/f_−(j). Then δ_+=(3/4)P(a)P(b), δ_−=(1/16)Q(a)Q(b). Because v/u=1/2, P(j) increases from P(1)=2/5. And Q(j)=(1−t)/(A+Bt), where t=(√3−2)^j attains its minimum at j=1. That last rational function decreases with t, so Q(j)≤Q(1)=4√3/5. Therefore δ_+≥3/25≥δ_−>0.

The reciprocal sum increases strictly:
```
1/[x(1−δ_+)]−1/x ≥ δ_+/x ≥ δ_−/y > 1/y−1/[y(1+δ_−)].
```
This proves the strict harmonic-mean ordering. All component length partitions can be represented by separated runs along the branch spacing; in particular both extremal shapes are attainable as translate arrangements. For r=3, the connected exponent is 437/1952, against 125/512 for three disjoint packets. As r increases in the exponent formula, f_+(r)~(3/2)2^(−r) while f_−(r) decreases more slowly because λ_+>1/2. The harmonic mean is therefore asymptotic to 2f_+(r). The actual-start sieve, including its cutoff in the parameter length, is the one established in the linked transfer note.

Archive routes: [bounded-wheel inverse noise](https://github.com/eliottcassidy2000/abstract-structures/blob/b7ea94aabdfb2e0790fe4622abc5b3bfb0359fa9/cards/marked-ray-escape/gilbreath-bounded-wheel-inverse-noise.md) for comparing reciprocal costs rather than raw densities; [the strong-tournament two-channel clock](https://github.com/eliottcassidy2000/math/blob/eea54c5da1eda75af5ce5ad770df7edb581b4794/research/strong_tournament_path_parity_trade_exact_odd_clock_seventeen_exception_20261214.md) for keeping the two factors separate up to the final read; [prescribed quadratic packet centers](https://github.com/eliottcassidy2000/math/blob/a2ad30cbfa970187bcaf90c3b64166b553e14579/research/gilbreath_many_quadratic_packets_marked_centers_and_uniform_launch_sieve_20261214.md) for why overlaps alter the sieve carrier. This does not bound an unrestricted prime gap run.
