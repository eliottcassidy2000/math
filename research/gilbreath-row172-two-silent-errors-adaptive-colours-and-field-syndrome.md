# Two silent whole-test errors: exact adaptive budget and a fixed BCH-style bank

Continue [the threshold-colouring reduction](./gilbreath-row172-silent-whole-test-error-threshold-colouring.md) and [Euler's sharp one-adaptive-parity repair](./euler-row172-adaptive-one-parity-repair.md). Use the same eight-million-prefix online row-172 reference problem, the whole-prime panel through C=6,943,751, and the bound U=164,310,829. Every bad candidate failure vector has weight at least two. Let G be its bad support-two graph and r=ceil(log₂ χ(G)); the known bounds are 1≤r≤11.

**Theorem.** After the unpooled bank, with two total silent errors allowed across it and all subsequent independently read parity queries, the exact worst-case adaptive number of supplementary binary queries to certify the reference row is **r+2**. Independent repeat readings of a parity are allowed here. In particular thirteen suffice with the known threshold colouring. Also a fixed bank of 27 extra parity checks suffices against any two total silent errors or four erasures.

## Sharp adaptive theorem

Write Y for the set of positive reported prime failures. If |Y|>2, the reference is incompatible with the error budget. The remaining cases are:

- **No reported failures.** Any compatible bad candidate must fail exactly two prime tests, an edge of G, and has already spent both errors in the original reports. Use the r coordinate queries of a proper binary colouring. The candidate returns their pair-XOR label, which is nonzero. At the first reported 1, independently repeat that query twice. Three ones imply the reference is impossible (it could have produced at most two); any zero from the repeated queries excludes every bad candidate consistent with the preceding transcript, since such candidates have no errors left. If all r initial queries report zero, all bad pairs are excluded. Worst case r+2.
- **One reported failure p.** A compatible bad support of size at least two must contain p and has at most one error left. The true tape also has at most one remaining error. Read that coordinate independently three times and take the majority.
- **Two reported failures p,q.** The true tape has no remaining errors. Read p twice and q once. Any compatible bad support containing both p,q would need three supplementary errors to report three zeros. A support containing only one of them must already spend both errors in the original reports (at least one missing p or q and one new failing test), so at least one of the three queries exposes it. A support containing neither is incompatible with the two-error budget.

For the lower bound, follow an adaptive algorithm on the all-zero original reports and the all-zero supplementary transcript. Its first r−1 queries cannot distinguish every edge: their columns give fewer than χ(G) labels. There is an edge whose true pair-XOR transcript agrees with the all-zero path through these queries. The bad candidate can realize all-zero original reports by spending both of its errors there and then answer every supplementary query honestly. Its first differing supplementary answer must occur at query r or later. The reference can still imitate two positive answers on that candidate's path. Consequently a third positive answer is required to reject the reference, and this needs at least r+2 supplementary queries in the worst case. This proves the exact theorem, despite not yet knowing the chromatic number of the actual bad-pair graph.

## Fixed bank: the prime product bound supplies a smaller syndrome register

Every nonempty failure support must contain a small prime p≤sqrt(U): if a failing prime exceeds sqrt(U), any composite it divides must contain another prime factor ≤sqrt(U), which is also tested. There are only 1526 small odd primes. Assign them distinct nonzero labels x in F_(2^11); give all larger primes the zero label.

Use the two field coordinates
[
 \sum b_p x_p,\qquad \sum b_p x_p^3.
]
These are 22 binary parity checks. Any nonempty set of at most four distinct nonzero labels has at least one nonzero coordinate. One or two labels already have nonzero sum; for three with zero sum, the cube sum is the nonzero product of the three labels; for four with zero sum, put the fourth equal to x+y+z and the cube sum becomes (x+y)(x+z)(y+z), again nonzero. This is the four-term binary Vandermonde mechanism, and works in any characteristic-two field regardless of representation.

Now encode those 22 syndrome bits by a binary shortened Hamming [27,22,≥3] code: choose 27 distinct nonzero columns in F₂^5 including the standard basis; the kernel of the resulting five-by-27 check matrix has dimension 22 and no words of weight one or two. Use systematic encoding with the standard-basis columns as the five parity positions. Each encoded coordinate is still one binary linear functional of the original whole-test bits and can be read as one independent supplementary parity.

Any bad candidate with two, three or four original failures contains a nonempty set of at most four small labels, so its supplementary codeword has weight at least three. Its full transcript distance from reference is therefore at least five. Bad supports with five or more original failures are already at least five away. This proves the 27-check fixed certificate for two errors or four erasures. It is not claimed to be the optimal fixed bank.

This construction keeps only the small-prime product wedge, then carries the additive and cubic registers together until the nonlinear comparison is settled. The all-zero path argument supplies the exact adaptive lower bound, the K4 XOR mark supplies the edge labels, and the two-moment field syndrome is a finite example of why a joint marked comparison can replace far more individual reads. No actual prime-gap distribution statement is inferred. All assertions concern the finite coarse-data reconstruction panel and the stated independent-reading error model.
