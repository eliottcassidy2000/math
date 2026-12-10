# Erdős #25: a small-cofactor cover for first-digit conflicts

**Status: PROVED sufficient condition for endpoint nullity.** The
unrestricted [private-endpoint question](https://erdosproblems.ai/wiki/research/erdos_25/unresolved_estimates#private-witness-reduction-for-endpoints)
and [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remain OPEN.

Let m_i be strictly increasing, r_i≥m_i, and r_j not congruent to
r_i modulo m_i for i<j. Fix a finite prime set S. On an edge m_i|m_j
one need not classify *every* shared prime: it suffices to exhibit
one conflict, i.e. a p at which the endpoint labels differ modulo the
p-primary part of m_i. Let h(p)≥1, with log h(p)=o(log p).

**Theorem.** Suppose each comparable pair m_i|m_j admits a conflict p
for which at least one of the following holds:

1. p is in S or p² divides m_j.
2. Either endpoint of the edge has modulus p q with q≤h(p).

Then the endpoint set is logarithmically null. In condition 2,
the choice of side is arbitrary and can change from edge to edge.
The result applies when p occurs just once on both sides, even if
these conflict primes have divergent reciprocal sum. If h(p)=p^η
for a fixed 0<η<1, the upper logarithmic density is at most
log(1+η), with no other term depending on h.

## Cover, then chart

Remove the moduli in the arithmetic set

    B_h = { p q : p prime and 1≤q≤h(p) }.

Every surviving comparable pair has at least one type-1 conflict.
Use the [squarefull-core chart](erdos25_private_endpoints_nonsummable_shallow_erdos_20261210.md):
include in d each full prime power at p∈S or with exponent at least
2, and chart by (d,r mod d). If two quotients in one chart were
comparable, the complete moduli would be comparable, and their
type-1 conflict would lie in the common d, contradicting equality
of their chart residues. Thus the quotients are primitive. The
earlier Behrend calculation gives O_S((log log X)^(-1/4)) normalized
mass for the surviving endpoints. This uses *one* decisive
coordinate per edge, not the stronger requirement that all
conflicting coordinates be in the core.

It remains to pay only Σ_{m≤X,m∈B_h}1/m, since r≥m and moduli
are distinct. For any fixed η>0, except at finitely many p we
have h(p)≤p^η. The finitely many exceptional primes yield only
finitely many extra moduli. The exact calculation below gives
an upper limiting normalized mass log(1+η); let η tend to zero.
This handles an endpoint cover rather than counting the number
of conflict edges or the number of conflict primes.

## Exact cost of the power envelope

For h(p)=p^η with 0<η<1, p is the unique prime of p q exceeding
sqrt(p q), so the decomposition has no duplicate moduli. Consequently,

    Σ_{m≤X,m∈B_h} 1/m
      = Σ_{p≤X} H_floor(min(p^η,X/p))/p
      = Σ_{p≤X} (log p)/p · g(log p/log X) + O(log log X),
    g(u) = min(η, 1/u−1) on 0<u≤1.

The error uses H_floor(y)=log y+O(1) for y≥1. The elementary
weighted prime estimate Σ_{p≤t}(log p)/p=log t+O(1) follows by
dividing Σ_{n≤t} Λ(n) floor(t/n)=log(floor(t)!) by t, using the
Chebyshev bound on ΣΛ(n), and removing the convergent prime-power
tail. This estimate also gives Σ_{p≤X}1/p=O(log log X) by partial
summation. Applying it to the bounded monotone g gives the weighted
prime sum = log X·∫_0^1 g(u)du + O(1). The split at a=1/(1+η)
gives ηa+∫_a^1(1/u−1)du=log(1+η). Thus the *cover fee* is sharp
for the arithmetic envelope, not a claim of sharpness for
actual private endpoints.

## What this keeps and what it loses

The earlier depth chart preserves a conflict only when a square
or S-primary core sees it. The cover also removes a genuinely
shallow conflict if its controlling prime nearly exhausts one
incident modulus. It pays vertex weight only once, even if that
vertex participates in many comparisons. In particular, a pair
p|p q can be covered by the prime row no matter how large q is.
Conversely, a prime dividing comparable moduli only once and
having polynomially large cofactors on both sides is not
discharged. A useful next question is whether integer privacy
forces a cheap weighted cover of those balanced shallow edges,
or instead forces a large common factor that a different chart
can retain.
