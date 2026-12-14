# Near-dyadic Gilbreath rows mix on polynomially many separate phases

On a band of the actual prime-sign tape, let Q divide 1+S^D over F₂, and let R=(1+S^D)/Q have W nonzero coefficients. Write y=Q(S)x, where x is the mod-four bit of the odd primes. A phase means a residue class of output starts modulo D. Call it mixed if **both** values of y occur in that phase within the band.

**Theorem.** Fix 0≤u<v≤1, δ>0 and ε>0, with u<v−δ. Uniformly for N^u≤D≤N^(v−δ) as D tends to infinity, the number of distinct mixed phases among y-starts in [N^u,N^v] is ≫D^(β−ε)/W, where β is the supremum of real parts of the zeros of L(s,χ₄). In particular β may be replaced unconditionally by 1/2. For h=D−1 and dyadic D, W=1; for h=D−1−2^j, W=2. At those depths the polynomial count of both colors holds *in the same residue phases*, and cannot be accounted for by a small set of bad columns or by any phase-dependent coloring of otherwise clean columns. The conditional fixed-ratio form in [Erdős's bound](https://github.com/eliottcassidy2000/math/blob/7d6c7c55f81dfee524c1322895082d73c237e913/research/gilbreath_twisted_template_hamming_weighted_polynomial_color_floor_20261214.md) similarly forces ≫D X^(β−1)/W mixed phases (and at least one) when the zero-edge is attained and the period fits the block.

## Exact footprint lemma

Take a sign block of length M>D and use only the output starts whose underlying inputs lie inside it. Take **any** D-periodic candidate pattern c for y, not just a constant. Let P⊂Z/DZ be the set of phases on which at least one output differs from c. The identity
```
x[i+D]+x[i] = (R c)[i] + (R(y-c))[i]
```
has a D-periodic twist τ=R c. A shift comparison can fail its own twist only in P−supp(R) modulo D. On every residue chain outside that footprint, start at the first element and extend using the chain's own twist. All those chains agree with the resulting ordinary 2D-periodic sign template; every remaining chain has at most ceil(M/D) entries. Hence
```
distance to a 2D-periodic sign template <= ceil(M/D) * |P−supp(R)|
                                          <= ceil(M/D) * W * |P|.
```
Choose c phase by phase so P is exactly the set of mixed phases; a phase not encountered may be assigned arbitrarily. The same argument works for a phase mask fixed in advance, or for a different phase-dependent expected bit every D columns.

## Insert the known spectral input

Use the suffix-robust unconditional [prime-sign Hamming theorem](https://github.com/eliottcassidy2000/math/blob/0698e030/research/gilbreath_prime_sign_hamming_distance_from_periodic_templates_20261214.md) in the same subblock as Erdős: discard starts up to N^u, and end at floor((2D)^A) with A>1 chosen close enough to 1 that A(v−δ)<v and (A−1)(1−β)<ε/2. The prefix omitted has rank at most D, hence admissible. Every 2D-periodic template costs ≫D^(Aβ−η) edits, while each footprint phase costs at most O(D^(A−1)) edits. Choose η<ε/2. The conditional fixed-ratio variation uses X^β/log X edits with M≍X/log X as in Erdős. The theorem uses different information from the [previous sparse gap cofactor](https://github.com/eliottcassidy2000/math/blob/86782e7e10beb235bd9b8f1b1746b7ed8b219965/research/gilbreath_sparse_quotient_two_color_floor_near_dyadic_rows_20261214.md): it retains the twist separately on every phase.

This is a parity result. It does not imply uniform spacing of the mixed phases, a two-color count in every short collar, or an integer-height bound. The exact footprint (a modular sumset rather than a multiplicity) is the appropriate input if a later wall argument can constrain the geometry of its exceptional phases.
