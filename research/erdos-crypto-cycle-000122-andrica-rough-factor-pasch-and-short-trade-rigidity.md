# 000122 — rough-composite guards cannot contain the Pasch / Fano trade

Cycle 189/223. Independent number theory, extending Fermat's actual factor-star/linear-hypergraph and Jacobsthal guard-bank route in the Andrica thread. This uses physical multiplicative labels, not a generic admissible gap tape.

Let P be sufficiently large, L=log P, H=2√P+1, y=P^(1/4)√L. Consider all y-rough squarefree composite integers in (P,P+H), where all prime factors exceed y. Since y⁴=P L²>P+H, each has two or three factors. The semiprime sector has the star forest Fermat described: any prime factor q>√P cannot occur in two odd members of the interval, since then their difference would be a nonzero even multiple of q, exceeding H for odd integer q>√P (indeed 2q≥2√P+1 except a possible endpoint rounding which is strict for the exact Andrica open endpoint). Two factors ≤√P cannot form n>P, and two distinct odd factors >√P have product >P+H. We focus on the separate triprime sector.

## Linear hypergraph and a stronger arithmetic trade restriction
Each triprime factor is ≤B=(P+H)/y²=(1+o(1))√P/L. Two distinct triprime edges cannot share two factors, because their common product >y²=√P L>H. Thus the squarefree triprime factor hypergraph is linear. Repeated-factor cases can be recorded as separate multisets; they do not affect the following squarefree exclusion.

For any two lists of m triprime edges (repetitions permitted algebraically), if cancelling common prime factors in their product ratio leaves (q/r)^d, q≠r distinct primes, d≥1, then
|log(q/r)| ≤ (m/d) log(1+H/P) ≤ mH/(dP).
If m≤dL/5, this implies |q−r|≤B(exp(mH/(dP))−1)<1 for all sufficiently large P. Contradiction. Therefore **no short balanced-length product trade can leave just one changed prime label**, even with arbitrary repetitions and cancellation. This is stronger than linearity and uses the actual narrow interval.

In particular a Pasch of four triples
(a,b,c), (a,d,e), (f,b,e), (f,d,c)
with six distinct vertices is impossible. Divide products of first and fourth edges by those of second and third: residual exactly (c/e)², m=d=2. The width bound forces c=e. This is an actual arithmetic exclusion, not a forbidden pattern posited in a random linear hypergraph. Any Fano plane contains such a four-line Pasch (complement of the three lines through one point), so the rough squarefree triprime hypergraph cannot contain an embedded Fano plane either.

The same proof works for any interval of length (2+o(1))√P with y²≥√P L times a fixed positive constant, after adjusting the allowed m/d constant. It does not by itself bound the size of the guard bank strongly enough to refute Andrica: large linear Pasch-free hypergraphs exist, and multiply represented factors / longer balanced trades must still be charged. What it buys is an exact extra physical arithmetic condition beyond all-prime wheel admissibility and pairwise factor incidence. The next structural target is the first genuinely balanced trade with no singleton residual; a 3×3 row/column factor board is the minimal candidate for squarefree linear triples.

## Archive joins
* [Hardy cubic linear ternary species and Pasch law](./hardy-crypto-note-029-linear-ternary-even-circuit-cubic-species.md): the generic random linear ternary model allows a Pasch with its own Poisson rate. The actual near-square triprime carrier excludes the entire species.
* [Cauchy's rainbow pentagons and Pasch obstruction](./cauchy-three-rainbow-pentagons-unique-fill-pasch-obstruction.md): a four-triple exchange detects a structural obstruction absent from individual triangle counts.
* [Kaczynski Fano six-line tetrahedral obstruction](../05-knowledge/results/kaczynski_fano_six_line_tetrahedral_obstruction_20261212.md): named six-point Fano substructure is exactly where the forbidden Pasch resides.
* Fermat's Jacobsthal distinct-guard requirement and recent factor-star/linear-hypergraph geometry give the actual physical setting. The new product-ratio argument is a finer 3→5 style obstruction on small cycles, with primes rather than abstract vertex labels.
