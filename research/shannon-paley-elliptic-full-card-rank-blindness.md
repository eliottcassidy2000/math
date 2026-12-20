# An exact Paley read of elliptic Frobenius that cannot see rational rank

**Exact local read and explicit rank separation.** The [December 19 rank preprint](https://github.com/openai/math/blob/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex) identifies rational rank with central order of vanishing, not with a single Euler factor. Its introduction records the good-prime factor 1−a_p T+pT²; the leading-term formula is distinct. The theorem below is independent of the preprint's proof.

## From three roots and one moving vertex to the Euler factor

Use Paley(F_q) for q≡3 mod 4 and a marked root triple R={a,b,c} for E:y²=(x−a)(x−b)(x−c), with distinct rational roots over F_q. Use x→r when χ(r−x)=1. Let S and T count vertices outside R sending all three arcs into R or receiving all three arcs from R, respectively. Then

    a_q = 4(S−T).
    a_q = q−3−8T  if the marked root triple is cyclic,
          q−7−8T  if it is transitive.

Indeed the product of a moving vertex's three signs is −χ((x−a)(x−b)(x−c)). The single-sign sums over x outside R add to zero, by regularity and skew symmetry on R. The indicator difference for the two unanimous cases is one quarter of the sum of the three individual signs and the triple product; thus mixed marks cancel after averaging. For the second formula, common out-neighbors of a root pair number (q−3)/4 including any root completing the pair. Equivalently the sum over x outside R of the three pair products is 0 in the cyclic case and −4 in the transitive case: full-column pairs sum to −1, and the internal pair products at the third roots are respectively (−1,−1,−1) and (1,−1,1). Expanding the common-sink indicator therefore gives the displayed offset. The cyclic/transitive distinction reads precisely which of the two possible trace residues modulo 8 occurs. Direct replay checked both equations on 19,777 triples over p=3,7,11,19,23,31,43.

Compare [Riemann's irreducible cubic](https://github.com/eliottcassidy2000/math/blob/0e919eb5b9ed1a76c58b4cc48e40cf30830752c1/05-knowledge/results/riemann_paley_cubic_root_tournament_reads_elliptic_frobenius_20261212.md): over an odd-degree splitting field the trace uses only marks in the base field. The present split construction uses all marks in one Paley tournament. The formulas are not statements about the unmarked ambient Paley tournament.

## Entire marked towers can be identical at all Paley primes

Take E_d:y²=x³−d²x for d=1 and 5. The former has rank zero by Fermat's square-area theorem. The latter has the point (25/4,75/8), of infinite order by Nagell–Lutz (or the classical [congruent number curve criterion](https://arxiv.org/abs/1803.09604)). Both have good reduction at every prime p≡3 mod 4.

Over each such p, exactly one of 5 and −5 is a square. Multiply labels by that square to give an isomorphism of the ENTIRE Paley tournament sending the unordered marked root triple {−1,0,1} to {−5,0,5}; it fixes the central root. The same multiplier works in every odd extension, compatibly with inclusion and Frobenius. In fact swapping the two outside roots is the only relabeling this construction needs. So the infinite collection of these abstract marked tournaments, not just its Frobenius traces or four-vertex histograms, agrees despite the different rational ranks. A retained sign-label on the nonzero roots can break this specific symmetry. A prime outside the Paley class can also break it: direct counting at 13 gives a_13(E_1)=6 and a_13(E_5)=−6. On the Paley-class primes the trace itself vanishes by x↔−x. This example does not claim equality of the entire Euler products or of ordered arithmetic charts.

## Arbitrary finite sets of local arithmetic charts are insufficient too

For any finite set of primes and requested congruence depths, choose M≥2 divisible by sufficiently high powers of each. Put d=1−M⁴ and take the curve E_d above. It contains

    (X,Y)=(d/M²,d²/M³).

Substitution gives the equation because d=1−M⁴. The x-coordinate is nonintegral since gcd(d,M)=1, so the point has infinite order by Nagell–Lutz. At each chosen prime d is a local square (for 2 ensure M is even), and the local unit square-root scaling gives an isomorphism taking the ORDERED roots −1,0,1 to −d,0,d. The equations themselves agree modulo any requested depths if M is sufficiently divisible. In particular one may match the named local tournament observations at every chosen good odd prime and across all its extension fields, even observing the full local model up to isomorphism. The construction can yield infinitely many distinct square classes: in each new round choose a new odd prime l≥5 absent from all earlier twist supports and impose M≡1+l mod l² along with the other conditions. Only M−1 out of (M−1)(M+1)(M²+1) is divisible by l, exactly once. The square classes of d and −d give the same E_d, but the fresh odd valuation separates both from all earlier ones.

The point of the two obstructions is different. The first is a specific infinite bank which misses rank by symmetry. The second rules out a uniform rank reconstruction from any fixed finite bank, even one retaining the full locally marked models. Neither challenges a theorem using the full global L-function or input equations over Q.
