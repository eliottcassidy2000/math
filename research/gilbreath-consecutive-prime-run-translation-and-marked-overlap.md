# From wheel-admissible rails to actual consecutive-prime runs

Fix integers (0<d<g). A four-phase rail of (n) points, starting at (s), has successive gaps (2g,2(g+d),2g,2(g-d)), repeated, truncated at (n-1) gaps. Let (L(n)) be any certified lower bound on (log g) for admissible versions of the *same* rail. For a fixed amplitude, the [single-start exponent](https://github.com/eliottcassidy2000/math/blob/d4f802fce6fa84191e75a085772203577752685c/research/gilbreath-physically-marked-starts-primorial-exponent.md) gives (L(n)=(1/3-o(1))n) when the singular wheels pass. The bound for an amplitude bank cannot be used for only one rail.

## A short-interval transfer

Suppose every half-open interval of integer length H inside [X,2X] contains at least K ≥ 1 primes. If the rail consists of actual consecutive primes in this range, its endpoint distance D lies in [2g(n−1),2g(n−1)+2d]: the correction is either 0 or 2d. Tiling from the left end by full half-open intervals of length H gives K floor(D/H) ≤ n−1; the last prime is excluded. Consequently

    2(n−1) exp(L(n)) ≤ D < H(1 + floor((n−1)/K)).

In using a wheel lower bound up to primes ≤ n, no named prime equals a wheel prime if (n<X), as it is for runs in ([X,2X]) when (X) is large. A chosen lower bound using larger wheel primes should similarly keep those primes below the left endpoint.

Here are three readings, for fixed (d) with an admissible singular case:

- The [Baker–Harman–Pintz short-interval count](https://doi.org/10.1112/plms/83.3.532) supplies (H=C X^{21/40}) and (K ≫  H/log X). Hence (n=O(log X)) first, by the single-gap bound (g=O(H)), after which (n<K) and (D<H). The leading bound is (n ≤ (63/40+o(1))log X). The exact inequality keeps a factor (n-1) that a max-gap-only argument loses.
- A conjectural uniform Cramér gap bound supplies (H ≪ log^2 X) with (K=1). It gives (n ≤ (6+o(1))log log X) without needing any individual prime-tuple existence conjecture.
- A stronger Cramér-scale short-interval *count*, (H ≪ log^2 X) with (K ≫ log X), gives (g ≪ log^2 X/(n-1)) rather than merely (g ≪ log^2 X). Apply this to an exact wheel bound via (L(n)+log(2(n-1))<log H). No second-order asymptotic for (n) is implied by knowing the leading asymptotic of (L) alone.

These are bounds on the specified four-phase pattern, not on arbitrary constant parity runs in iterated differences. The latter would need a structural reduction to these rails or another class with a certified (L).

## The overlap obstruction is independent of prime gaps

Suppose two length-(n) rails with the same (g,d) start (2r>0) apart and each claims to be an actual consecutive-prime run. If (nge2), the second starting prime cannot occur strictly in the first gap, so **(gle r)**. In particular the marked (r=d) wheel example is never two actual runs, although its offsets can be wheel-admissible at all lengths.

If the overlap contains the first *three* named points of the later rail, it must start at point (j) of the earlier rail and the next two gaps must both agree. Of the four phases, only phase zero begins with ((2g,2(g+d))), since (0<d<g). Therefore (4mid j) and (2r=2gj), or **(r=4gk)** with (k=j/4ge1). Conversely this alignment merges the demands into a single consecutive rail of **(n+4k)** points. It is not a pair of independent (n)-point tests.

For any finite collection of marked rails, there is an exact structural test: no named point of any rail may lie strictly between consecutive named points of another. If that fails no integer translate can realize the demands. If it passes and the full union of named offsets is admissible, **Dickson's conjecture implies infinitely many realizations as consecutive rails**. To see this, enumerate the finite set of unwanted interior offsets. For each choose a distinct prime larger than the entire offset diameter and prescribe the translate to be its negative modulo that prime. CRT gives a progression on which these interior offsets are composite for all sufficiently large translates. The named forms on that progression are admissible: a newly assigned prime sees no named collision, and every other prime sees an invertible change of variable and the original admissible union. Apply Dickson to the named forms. This is the interior-composite step of [Banks–Freiberg–Turnage-Butterbaugh](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/167/3/83188/consecutive-primes-in-tuples), here with Dickson to get every named point rather than a subset.

An explicit cap is available without asymptotics. Let q be the first odd prime not dividing g. The indices 0,4,8,… are an arithmetic progression of stride 8g. If all named primes exceed q, there can be at most q−1 of these indices, hence n ≤ 4(q−1). With g ≤ r, one may replace q by the first odd prime whose odd primorial exceeds r, yielding a bound without knowing g.

In particular, for a singleton nonsingular amplitude such as (d=3), arbitrary lengths on one rail are compatible with Dickson, while fixed physical separation (2r) bounds all marked double runs (above the wheel exceptions) via (L(n)lelog r); in the overlapping regime use (L(n+4k)lelog r). The conditional existence statement and location-dependent upper bounds can both be true. Neither proves Gilbreath or a global Cramér bound.
