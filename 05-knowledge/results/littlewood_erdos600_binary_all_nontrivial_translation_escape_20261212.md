# No binary trap with any nontrivial translation symmetry

**Theorem (checked finite exhaustion).** For the 81-point affine-polar base, every connected triangle-preserving double cover whose binary gauge class is fixed by a nonzero translation admits an edge with one or two old common neighbors. Thus a connected binary trap, if one exists, has trivial translation stabilizer. The proof combines the prior [singular-line result](https://github.com/eliottcassidy2000/math/blob/62557675fa63c14dfa4b5372ef5b61019767c4e9/05-knowledge/results/littlewood_erdos600_binary_singular_translation_line_escape_20261212.md) with a new independently checked UNSAT certificate for a nonsingular line. This is not a solution of the unrestricted binary problem or [Erdős #600](https://www.erdosproblems.com/600).

Any nonzero translation generates a line of order three. For \(Q(a,b,c,d)=ab+c^2+d^2\), isometries are transitive on nonzero vectors of a prescribed norm: use a reflection in the difference, or in the sum followed by negation. The similitude \((a,b,c,d)\mapsto(a,-b,c+d,c-d)\) multiplies \(Q\) by \(-1\) and so preserves the graph. Hence only one nonsingular line needs to be tested, represented by the span of \((1,1,0,0)\).

Average the voltage over the line and do the same for the gauge. This works over \(\mathbb F_2\) since three is odd, so the average is an invariant representative of the original class. An invariant coboundary can be represented by an invariant potential. Work on 27 quotient vertices, with one edge bit per chosen direction and quotient vertex. Impose flat triangle parity and fix a spanning tree of the quotient to gauge zero. Thus a nonzero vector of edge bits in the normalized chart means exactly a connected cover, not just a nonzero choice of gauge.

## Formula and independent proof check

The [standalone Python generator](https://github.com/eliottcassidy2000/math/blob/8df86e6db70e74dfd89323f7219a176ebb97990c/research/replays/erdos600-binary-translation-cover-sat.py) constructs the six routes on each base gap from the quadratic form itself. Fix a route as reference. Relative route weights allowed in a trap are precisely the five-bit zero word or words of weight three (normalizing by the reference either preserves or complements the raw six-bit word). For each gap direction and quotient start, introduce five relative bits. Encode each defining XOR by forbidding its wrong parity assignments, and each gap by forbidding its other relative words. A single nonzero clause rejects the all-zero gauge class. Every generated clause is an equivalence test or an explicitly stated requirement; eliminating auxiliary variables gives exactly the connected traps in the quotient.

For the nonsingular representative the CNF has 4,320 variables (270 old-edge bits and 4,050 auxiliary relative bits) and 82,917 clauses. Both CaDiCaL 1.9.5 and Glucose 4.2, through PySAT 1.9.dev27, returned UNSAT. A second generator, using lexicographic coordinate tuples rather than the original packed ternary chart, produced the same variable and clause counts and the same status with both solvers. For the published generator, [DRAT-trim](https://github.com/marijnheule/drat-trim) returned `s VERIFIED`, checking a core with 49,615 lemmas, 1,130,289 resolution steps and no RAT lemmas. This validates the emitted proof, not only the solver's verdict.

```sh
python -m pip install 'python-sat==1.9.dev27'
python erdos600-binary-translation-cover-sat.py nonsingular --cnf nonsingular.cnf --proof nonsingular-cadical.drat
drat-trim nonsingular.cnf nonsingular-cadical.drat
python erdos600-binary-translation-cover-sat.py nonsingular --solver glucose42
```

SHA-256 for the replayed CNF: `7623543cc0d4bea230e62cde4b8cf823f6949e85f82c70212245700b6173a8a2`.
SHA-256 for its CaDiCaL trace in this run: `b038710fe5ebad9393f9269149ff0db966290b09008c8aec0be1fb089d63d891`.
The generator also exposes the unrestricted instance, but no unrestricted UNSAT certificate is claimed here.
