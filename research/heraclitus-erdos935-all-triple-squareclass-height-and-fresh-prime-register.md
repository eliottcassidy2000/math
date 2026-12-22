# Erdős 935/367: all-triple squareclass obstruction, k−2 moving odd-power primes
2026-12-22. Unconditional necessary conditions from classical integral-point bounds, not a proof of the unrestricted #935(i)/(iii) or #367(i). The current [935 formal problem file](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/935.lean) (blob 0984ddbaed029f2690e2c5ce210ad16215c2feb7) labels (i),(iii) open and has explicit abc hypotheses in the corresponding variants. [367 file](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/367.lean) (blob 9a19a76de331f1bba2d8ea223371905f12f4f4e1) separates the open exponent from known Pell lower bounds. The proposed recent height manuscripts are not used.

Let k>=3 fixed, W=prod_{i=0}^{k−1}(n+i), S=W/B_2(W) the singleton-prime product, and H=prod_{p>k−1, v_p(W)>=3 odd}p. Then the following are unconditional and effective:

1. For every triple of distinct offsets a,b,c in [0,k−1], the squarefree kernel D_{abc} of (n+a)(n+b)(n+c) satisfies
    D_{abc} ≫_k L(n),  L(n)=(log n)^(1/42)/(log log n)^(23/42).
    Also its largest prime factor is ≫_k log log n.
2. S H ≫_k L(n)^(k/3), so B_2(W)/W ≪_k min(1,H/L(n)^(k/3)).
3. If B_2(W)>=δ n^k for fixed δ>0, then at least k−2 DISTINCT slots n+i have a prime divisor p≫_{k,δ} log log n with odd valuation at least 3. The primes for those slots are distinct. In particular at least k−2 fresh cubeful-prime witnesses, improving the sliding-consecutive-triple lower bound floor(k/3) in [the small-cubic-kernel audit](https://github.com/eliottcassidy2000/math/commit/ad1ca85b0366abc3b4f44012d3a5108934dfb60a). The abstract slot threshold k−2 is the exact transversal size of the complete 3-uniform hypergraph, as opposed to the consecutive-window hypergraph.

## Integral lift of any three offsets
Write the triple product as D w² with D positive squarefree. Put x=Dn, y=D²w. Then
    y²=(x+Da)(x+Db)(x+Dc)=x³+A₂x²+A₄x+A₆.
A₂=D(a+b+c), A₄=D²(ab+ac+bc), A₆=D³abc. Set X=9x+3A₂, Y=27y. Direct expansion gives
    Y²=X³+A X+B,
    A=81A₄−27A₂²,
    B=729A₆−243A₂A₄+54A₂³.
Its cubic roots are 3A₂−9Da, 3A₂−9Db, 3A₂−9Dc, distinct. The height M=max(1,|A|,|B|)≪_k D³ and |Δ|=9^6 D^6 ((a−b)(b−c)(c−a))². X≥9n. No equal-spacing requirement or divisibility assumption: all offsets give this honest integral chart.

Use Yann Bugeaud, [On the size of integer solutions of elliptic equations, Bull. Austral. Math. Soc. 57 (1998), 199–206](https://doi.org/10.1017/S0004972700031592), p.200 Theorem 1, specialized to Q (d=1, field discriminant 1). The theorem gives log(max(|X|,|Y|)) ≤ 35 log M + 100^100 |Δ|^7 (log |Δ|)^23. Thus log n ≪_k D^42(log(2D))^23, proving the first claim (if D>=log n it is immediate; otherwise log 2D=O(log log n)).

To bound the largest prime use the rational Corollary 1 of the same paper (p.201). If P is the largest prime of Δ, t the number of different prime divisors, then log(max(|X|,|Y|)) ≤ 35 log M + (100P)^(124(t+1)). The squarefree D has primes all dividing Δ, hence log M≪_k 1+θ(P) and t<=π(P). Chebyshev's elementary θ(P)=O(P) and π(P)=O(P/log P) now give log log n≪_k P. All primes of Δ outside D are <=max(3,k−1), so sufficiently large n requires P(D)≫_k log log n. This is an effective quantitative escape of the largest squareclass prime, not a statement about the unweighted radical of W.

The Bugeaud argument uses duplication to pass to a quartic algebraic point, then difference of conjugate root coordinates gives a unit equation; its theorem 1 uses different/discriminant estimates and regulator control, while the corollary uses only prime support. This has a real methodological link to our Project-06 inertia-orbit discriminant work, but no absolute-shtuka assumption is used.

## Simultaneous packing
For each i put S_i=prod_{p>k−1, v_p(n+i)=1}p and H_i=prod_{p>k−1, v_p(n+i)>=3 odd}p. For p>k−1 there is at most one divisible slot. Thus product S_i divides S, product H_i=H. And D_{abc}≤(prod_{p≤k−1}p)∏_{i in {a,b,c}} S_i H_i. This gives a uniform product lower bound ≫_k L(n) on every triple of values S_i H_i. Multiply all binom(k,3) inequalities: each value occurs binom(k−1,2) times, giving S H≫_k L(n)^(k/3). This exponent k/3 is sharp for the abstract all-triple product inequalities (equal values), not an arithmetic sharpness claim.

If B_2(W)>=δ n^k then S≤k!/δ for n>=1. Hence primes >max(k, k!/δ) in D_{abc} must be at an odd valuation >=3 in their unique slot. As the largest prime of D_{abc} is at least c_k log log n, for all sufficiently large n EVERY triple of slots includes one such marked slot. The complement of the marked set has size <=2, hence at least k−2 marked slots. Notice that this requires a prime of unbounded size, not just an unbounded exponent at a fixed prime. It follows in particular that on any hypothetical exceptional family the full cubeful part is distributed over all but two sites, not merely one per consecutive triple. This strengthens a finite support obstruction, not a pointwise n^(2+o(1)) bound.

## Three fresh archive interfaces and team connection
- [July Kikuchi hypergraph even-cover/Moore probe](https://github.com/eliottcassidy2000/math/commit/f9870965f45cc8d1ba386331a331f6fc47e60446) distinguished named palettes from raw cardinalities. Here the exact incidence structure is the complete 3-uniform hypergraph, whose hitting sets differ drastically from consecutive intervals; no even-cover theorem is imported.
- [October Heegner-7 squarefree-index Gauss-period audit](https://github.com/eliottcassidy2000/math/commit/43ee4f14e280cadd1261336ac324d67fd378615f) distinguishes squarefree field data from an integer modulus's full prime powers. Our D similarly forgets even valuations, so the largest-prime escape cannot be inferred from an increasing even exponent alone.
- [September 9,16,25 square-sum zigzag simultaneous Pell audit](https://github.com/eliottcassidy2000/math/commit/d47b8053622cb3ef5610630178ea09ebf49c8b07) constrains two simultaneous distance equations, rather than just two independent Pell orbits. Our three-offset elliptic lift encodes simultaneous values without requiring fixed AP spacing; it is not a uniqueness result like that special Pell system.
- Littlewood's bounded cubic-support and the team's small-kernel count were the input; the extension to arbitrary triples is a different geometric family. Unlike the announced height theorem's fixed-step tests, the present proof needs neither that theorem nor abc; its logarithmic quantitative lower bound is much weaker than a full polynomial-power bound. Next seek an all-triple estimate that controls cubic marks by height, rather than just forcing them to escape.
