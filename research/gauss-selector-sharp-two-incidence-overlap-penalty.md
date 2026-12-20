# The sharp penalty for at least two reused endpoints

Refine [Fermat's one-overlap extremum](https://github.com/eliottcassidy2000/math/blob/2f073e89892a79e49999a740a952705cd82647ae/research/fermat-selector-exact-second-best-overlap-penalty.md). For e≥3 distinct forbidden pairs on N labels, 2e≤N, define the endpoint deficit s=2e−|union of edited endpoints|. A uniform omission has exactly r distinct labels. Among all families with s≥2, a **four-vertex path P₄ plus e−3 isolated pairs** maximizes the hit probability, simultaneously at every quota. Relative to the disjoint matching hit probability, its exact loss is

    [x^(r−3)] (2+3x)(1+2x)^(e−3)(1+x)^(N−2e) / binom(N,r).

Relative to the one-overlap optimum the exact additional loss is obtained by replacing (2+3x) with (1+x). There can be ties, for example the two disjoint two-edge paths at quota three. The result is a bound on physical selector edits, not on prime adjacency.

## Proof

Splitting one shared incidence onto a spare label can only increase the hit count, by Fermat's paired-sample injection, and raises the number of occupied endpoints by exactly one. Thus each family with s>2 is dominated by one with s=2. Spare labels remain available since 2e≤N. It remains to compare all s=2 shapes.

A connected edge component with m edges has at most m+1 vertices and hence contributes at least m−1 to the endpoint deficit. Components contributing zero are single edges. A component contributing one is P₃. The only connected component contributing two is a three-edge tree, either P₄ or the three-edge star. (A triangle has deficit three.) Thus the only models to compare are P₄, the three-edge star, or two separate P₃s, each with as many extra isolated pairs as needed.

Let a=1+2x be the independence polynomial of a pair. Pad the exceptional components with isolated labels until they occupy two labels per edge. The padded independence polynomials are

    P₃:              b = a² + x³
    P₄:              p = a³ + x³(2+3x)
    three-edge star: s = a³ + x³(3+5x+x²).

The independent-set count at degree r equals the no-hit count. All comparisons are coefficientwise after multiplying by the remaining factors. The star has s−p=x³(1+x)², so is never better than P₄. Comparing with two P₃s at four edges gives b²−pa=x⁴a+x⁶, also nonnegative coefficientwise. The leading difference is at degree four, even though both shapes have the same count of edited pairs and of incident pairs of edited edges. Finally p−a³ is the claimed matching deficit, and p−ba=x³(1+x) gives the increment beyond one overlap. Common isolated labels account for the factor (1+x)^(N−2e).

The proof transfers to alternative quota laws by mixing these coefficientwise inequalities; no asymptotic expansion is required.

**One more forced overlap is free at the optimum.** A triangle padded by three isolates has polynomial (1+3x)(1+x)^3 = p, since a triangle plus one isolate and P₄ have the same independence polynomial 1+4x+3x². A triangle plus e−3 disjoint pairs has endpoint deficit three. Accordingly the same sharp formula applies if the required deficit is at least three, not just at least two.
