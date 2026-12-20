# The first triple carry is visible to every nonzero parameter, except at F16

[Euler identified the first triple-carry orbit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ecd086f61a44174feb57dfc52b8ec75e877ca46a/research/euler-project11-hyperbola-first-triple-carry.md). Its visibility is sharp: for field degree **g≥5, every nonzero parameter detects that cubic bit, even modulo arbitrary lower-carry corrections at the same degree.** The boundary case g=4 has exactly one exceptional parameter span, F₂, where the cubic can hide after adding the opposite-pair quadratic. In particular the first F32 cubic at degree 52 cannot hide from any nonzero observer.

## Detect the coefficient of one ordered pair in the third difference

Use the [exclusive/shared block translation](https://github.com/eliottcassidy2000/math/blob/a59af50e31f01d1e6a4b712feef015917c2deff7/research/project11-tame-hyperbola-normal-parameter-full-defect.md) and let Z=XY denote the one-variable pure shared block. The cubic P(Z) is the sum of Z^(2^a+2^b+2^c) over distinct rotations of the balanced triple. All other terms in this block at the first triple-carry degree have binary Hamming degree at most two. Other exclusive blocks are separate under translation and cannot cancel this one.

Write Δ_z P(Z)=P(Z+z)+P(Z). If a corrected P is blind at parameter z, then Δ_xΔ_yΔ_z P(0)=0 for all x,y: taking two more differences kills every correction of binary degree at most two. For one triple, the third difference is the sum over the six permutations assigning x,y,z to its three spots, since each must appear for a term to survive. Thus, for two fixed distinct spots a,b, the coefficient of x^(2^a)y^(2^b) equals

    Σ_(c: {a,b,c} is a rotated triple) z^(2^c).

This polynomial in x,y is already reduced. In particular any pair with a **unique completion** gives a nonzero coefficient for all z≠0, so the third difference cannot vanish.

## Balanced triples have a unique completion except at four bits

Let g=3m+r.

* If r=0, the triple is one residue class mod m, with three positions. A pair at gap m belongs to a single such class, so has a unique completion. Equivalently the cubic is a traced cubic norm, whose relative alternating three-direction determinant is nonzero after fixing any nonzero direction.
* If r=2, the balanced gaps are (m,m+1,m+1). Use the ordered pair at distance m. Only the unique smallest gap has that distance; an arc using two gaps is longer. Rotating that particular gap onto the named ordered pair fixes the completion.
* If r=1 and g≥7, use the ordered gap m+1 in (m,m,m+1). It occurs just once, and any two-gap arc has length ≥2m>m+1. The same uniqueness argument applies.

For g=4 the balanced orbit consists of all four triples on the four positions. Every pair has two completions; as the named pair varies, their complements range over all pairs. The contraction is zero exactly when all four conjugates z,z²,z⁴,z⁸ agree, i.e. z∈F₂. This already rules out blindness for any parameter span containing a nonbinary parameter.

## The exceptional correction over F16

Let U_i=Z^(2^i) for the four cyclic positions. Here P=e₃(U₀,U₁,U₂,U₃)=Tr(Z⁷), and translating by the sole nonzero binary parameter shifts each U_i by one. Direct expansion gives Δ₁P=U₀+U₁+U₂+U₃: the degree-two terms each occur twice, the degree-one terms each occur three times, and the constant term occurs four times. The opposite-pair quadratic

    B=U₀U₂+U₁U₃=Tr_(F4/F₂)(Z⁵)

has the very same difference. Hence P+B is blind exactly for the binary parameter line (among nonzero Frobenius spans). The quadratic occurs at degree 20, below the cubic cap 28, so it is a legitimate correction. This is a one-bit increment to the blind quotient, not a claim that all other directions at that cap are visible.

The named ordered pair is the decisive local test: a singleton completion reads a Frobenius power of the parameter, whereas at four bits every completion comes in a pair. This is the same kind of hidden interaction as the atlas's distinction between separate projections and their joint overlap. Scope: finite observer ranks and filtrations; no retraction construction or integral descent.
