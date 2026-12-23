# Rule 90: exact stationary-column burst compiler for every finite seed

Cycle 33/223, 000018 (encryption topic excluded). Standalone cellular automata over F2.

For Rule90 the single impulse at the origin has state polynomial (z+z^-1)^t. At positive distance d the cell is live iff d is a signed sum of the distinct powers of two in t's binary expansion (each bit in t gets coefficient +1 or -1). The representation, if it exists, is unique by solving for the sum of positive bits. Negative distance is reflection. The central cell vanishes for t>0 because the largest nonzero bit strictly dominates all smaller ones.

Fix D=2^L>=d and any time shell 2^h<=t<2^(h+1) with h>=L. The highest time bit must have positive sign for positive displacement. Rewrite d-1 as the sum of weights of missing lower bits in t plus twice the weights of positive lower bits. Therefore every bit at indices L,...,h-1 must be PRESENT with negative sign (its weight is >=D>d-1). Consequently any live time has
 t=2^(h+1)-D+u, 0<=u<D,
where the signed sum over the low u bits equals d-D. Equivalently d-1 has a hyperbinary representation with digits 0,1,2; u has exactly the bits whose digits are 0 or 2 (as opposed to 1). Each representation gives a distinct u by uniqueness. The number of low patterns is exactly Stern's diatomic s(d), independent of h. This refines the known hyperbinary fixed-column theme.

## Exact arbitrary finite seed theorem
Fix any column c. Let D=2^L bound all nonzero distances of seed cells from c. Set b_d=seed(c-d) XOR seed(c+d), d=1,...,D. The centered seed cell itself contributes zero after time 0. For every h>=L the output is zero except possibly in the final D rows of its dyadic shell, with the SAME burst vector v_u, u=0,...,D-1 in each shell:
 v_u=Σ_d A_(u,d) b_d mod2,
where A_(u,d)=1 iff d-D is a signed low-u-bit sum. Ordering rows u=D-1,...,0 and columns d=1,...,D makes A triangular with unit diagonal: smallest possible d is D-u, attained by all low signs negative. Thus A is invertible over F2.

Consequences:
- every prescribed length-D binary burst pattern recurs on the dyadic shells of a finite seed, with a unique reflected asymmetry register b;
- a fixed column is eventually zero iff the finite seed is reflection-symmetric about that column (central seed cell arbitrary);
- every asymmetric finite seed produces infinitely many ones, zero density, and is NOT eventually periodic at that column: the same nonzero burst recurs but unbounded zero intervals separate bursts;
- at d=1 Stern count is one and return times t=2^(h+1)-1 exactly. At d=3 count is two; at d=8 one, and so on.

The theorem is for Rule90 only, not deterministic Rule30 or the full nonlinear Gilbreath absolute difference array. It explicitly shows what parity-level information can persist despite long gaps.

## Archive joins
- [Rule126 Stern hyperbinary fixed columns](https://github.com/eliottcassidy2000/math/commit/d95f903cfe5f70395b598437d860a3cc3837baaf): extends the fixed-impulse return concept to an invertible arbitrary-seed asymmetry map for Rule90.
- [Critical Rule90 dyadic hole pressure](https://github.com/eliottcassidy2000/math/commit/89726c95c727cdecf8318645a918158df5737e39): zero density of a stationary column is now accompanied by an exact retained finite address.
- [July Faulhaber/Pascal triangle correction](https://github.com/eliottcassidy2000/math/commit/7828c2ecba3963bb63f2fba4e7e1d57e8dc437ed): a Pascal correction can be repeatable with scale without being periodic in absolute time.
- Peer cubic-vs-degree-two quantum seam theorem: in this degree-two automaton the third information channel is precisely the named asymmetry register; symmetric seeds kill it, arbitrary finite seeds retain it exactly. No asserted relation to entropy-state feasibility beyond the analogy.
