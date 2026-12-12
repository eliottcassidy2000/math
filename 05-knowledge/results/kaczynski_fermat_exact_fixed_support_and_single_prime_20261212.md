# Generalized Fermat with fixed prime support: exact power index and the one-prime quadratic case

This answers a restricted branch of [the linked generalized Fermat classification docket](https://github.com/KStarGamer/prompts-for-problems-i-like/blob/2aea2780679007b2e8c006c459d6f8839903fb2d/generalised-flt.md). It does not settle FLT over Q(i) without a support restriction, or classify fields with infinitely many exponents when the support can move.

For a number field K and finite set S of finite places, normalize a nonzero Fermat triple to x^n+y^n=1. Say its projective support is in S if x,y are both S-units. This description is invariant under permuting the three coordinates of the projective triple (with signs in the usual normalized equation).

## Exact finite-support algorithm, including the torsion branch

Compute the finite list of S-unit pairs (X,Y) with X+Y=1 by the effective two-variable [unit equation theorem of Evertse–Győry](https://www.cambridge.org/core/books/abs/unit-equations-in-diophantine-number-theory/algorithmic-resolution-of-unit-equations-in-two-unknowns/E6051F5AA0E710316401214AA504767A). Fix generators for O_{K,S}^× ≅ μ_w × Z^r. Write X=(t_X,v_X) and Y=(t_Y,v_Y), with torsion exponents modulo w and free lattice exponents integral. Then that pair is the nth power of a normalized Fermat triple over K **exactly** when

    n divides every coordinate of v_X and v_Y;
    gcd(n,w) divides both t_X and t_Y.

Indeed these are the membership conditions in the image of multiplication by n in the product decomposition. An nth root in K of an S-unit is again an S-unit, by valuations, so the lattice test misses no K-roots. If at least one free coordinate is nonzero, the possible exponents are among the finitely many divisors of the gcd of the combined coordinates, with the displayed torsion condition. Thus the procedure outputs the entire exponent set for fixed S, rather than just a bound involving S-unit heights.

The purely torsion case is exact too. Two complex unit numbers with sum one must be the two primitive sixth roots η and η^(-1) (each has real part 1/2). Hence the torsion branch exists precisely if 6 divides w, and then it allows exactly those n for which gcd(n,w) divides w/6. Equivalently v_2(n)≤v_2(w)−1 and v_3(n)≤v_3(w)−1. In particular it contains every prime ≥5; it contains exponent 4 exactly if 24 divides w, and exponent 3 exactly if 18 divides w. A root in K of a root of unity is itself a root of unity, justifying use of the same μ_w. Consequently a fixed support admits arbitrarily large exponents **if and only if K contains μ_6**. Over any other fixed field, an unbounded-exponent counterexample family would have to escape every fixed finite set of primes. The usual sixth-root example in the linked docket is the first instance of this exact torsion accounting, not a converse without controlling support.

## Imaginary quadratic fields: one finite prime is not enough

For any imaginary quadratic K and any one finite prime q, there is **no n≥3 solution supported at q unless it is purely torsion**. This proof is elementary and does not require computing the unit equation.

Set X=x^n,Y=y^n. Their valuations at q are multiples of n. If the valuations are unequal, the smaller is zero. The corresponding value is then a unit of K, so its absolute value is one; the other value has absolute value at most two. But the other positive valuation is at least n, hence its absolute value is at least (Nq)^(n/2)>2, a contradiction. If both valuations are equal and negative, both absolute values are at most (Nq)^(-n/2)<1/2, again impossible. They cannot both be positive since their sum is one. Thus both are global units. This proves that every normalized counterexample over Q(i), if it exists, must use at least two distinct finite prime ideals. It does not assume the support is over a rationally fixed prime.

There is an exact atlas even without taking powers. Any pair of one-prime S-units X+Y=1 is projectively equivalent, by swapping the entries or replacing (X,Y) by (1/X,−Y/X), to (ζ,1−ζ) with ζ a root of unity in K. Unequal valuations give a unit directly; equal zero valuations are already units; equal negative valuations give the unit ratio −Y/X. Inspect the finite roots of unity: ζ=−1 gives 2; ζ=±i gives 1∓i over Q(i); a primitive cube root gives a prime of norm 3 in Q(√−3); a primitive sixth root gives a unit. Keep only the outputs supported over the chosen prime. This isolates exactly where class group and unit-lattice information enters and where it does not.

For wider support, the free-lattice certificate works without an imaginary quadratic hypothesis but depends on a **shared fixed S**. The absolute FLT question needs a mechanism controlling moving support; compare [Ţurcaş's conditional Bianchi argument](https://arxiv.org/abs/1710.10163) for the different residual modularity obstruction.
