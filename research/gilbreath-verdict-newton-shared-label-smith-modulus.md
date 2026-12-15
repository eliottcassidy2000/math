# When two cuts share a label, the minimum modulus can miss the minimum rank

The [exact Weil prime-power frontier](https://github.com/eliottcassidy2000/math/blob/11f0603ed597819563401dd2c0bbfc1cc59bf486/research/weil_gilbreath_verdict_only_newton_prime_power_frontier.md) relies on one separately weighted label at each cut. If physical labels must keep their same multiplicities across several cuts, use a jump matrix A. Include zero-target rows for transitions within a band. A verdict-only residue report is precisely the condition A w=u b mod n with u nonzero, where b is the alternating signed verdict jump (or zero for unchanged verdict). Copies are integer weights w, and rank counts copies.

Projection of a composite modulus still never improves either resource: retain any prime-power projection where u stays nonzero and keep w. But **one prime may have several Pareto-optimal powers**. The minimum modulus and minimum copy count are no longer the same Smith problem.

## Least possible exponent at a fixed prime

Choose an integral Smith form U A V=diag(d_i); put t=Ub. For zero Smith rows use v_p(d_i)=∞. Define
```
D_p = max { v_p(d_i) : t_i is a p-adic unit }.
```
For a nonzero primitive verdict jump vector the set of unit rows is nonempty. If D_p=∞, no power of p works. Otherwise the smallest modulus at p is p^(D_p+1).

Indeed write ν=v_p(u)<a for modulus p^a. Each scalar Smith row is solvable iff min(v_p(d_i),a)≤ν+v_p(t_i), with a zero right side treated as divisible by every power. For each unit t_i this forces ν≥v_p(d_i), so ν≥D_p. Conversely take a=D_p+1 and u=p^D_p; all nonunit rows now have zero right-hand side, and the remaining rows meet the divisibility condition. Transform back and lift every coordinate to its least **positive** representative if all labels must be included. Positivity imposes no feasibility obstruction without a rank cap.

The Smith coordinate change is not compatible with the positive-copy objective. In particular it does not prove that all feasible w are divisible by p when ν>D_p.

## Two sharp fixtures

With two mandatory shared labels and any odd prime p, choose the two cut rows (1,p−1) and (p−1,(p−1)^2). All jumps are positive and the second row is (p−1) times the first. Because the verdict drops are opposite, the condition implies p u=0; consequently any successful modulus projects to a p-power. At modulus p two copies are possible only with w=(1,1), which makes the first drop zero mod p. Rank three is attained by w=(2,1). At modulus p², the rank-two vector (1,1) gives the two drops p and p(p−1), exactly opposite. Thus the global Pareto frontier is exactly (p,3),(p²,2). At p=3 the cut rows are (1,2),(2,4).

Even if labels may be omitted, the single-prime shortcut can fail. At p=5 take rows (1,4,1) and (5,15,1). The combined jumps mod 5 are 1,4,2. The only two-copy cancellation is the first two labels together, but then the first jump itself vanishes mod 5. The vector (0,2,1) works at rank three mod 5; (1,1,0) works at rank two mod 25. Neither a zero-copy nor a one-copy choice works at 25, since none of the individual total jumps 6,19,2 is divisible by 25. This second example is a fixed-prime rank comparison, not a claim about its global Pareto points across all primes.

The [marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) distinguishes recovering a feasible lattice point from recovering it under an original-coordinate budget. The shared-cut test is another instance: the integral projection is exact, but copying is priced before the basis change. This is a finite observer model, not a claim that a specific Gilbreath prime chart has the shared jumps above.
