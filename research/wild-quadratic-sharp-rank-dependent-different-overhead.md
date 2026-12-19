# Sharp wild quadratic determinant overhead: floor(r/2) times the different

The [ramified trace-dual hull](https://github.com/eliottcassidy2000/math/blob/2182294c7c49a6507836be25a60b72132af842a/research/ramified-marked-projective-descent-trace-different-phase-hull.md) bounds the effect of the different one Smith coordinate at a time. In a totally ramified quadratic extension the sharp determinant bound is smaller: **the largest possible extra primitive determinant depth in rank r is floor(r/2)·d**, in tame or wild ramification. Here d is the different exponent measured over the extension. The result holds for pointwise frame rationalization conditional on generic rationality, not for the generic quadratic norm obstruction of a prescribed swap.

## Instability adds the same determinant cost in every phase

Let L be the lattice of a generic rationalization and S=Σ_σ σ L its stable hull. In each ramification phase j the least descended lattice M_j containing π^j L also contains π^j S, and is the same hull for both. Moreover π^jL⊂π M_j iff π^j S⊂π M_j: the latter contains the sum of the conjugates of π^j L, since π M_j is Galois-stable and conjugating π^j contributes only a unit. Thus precisely the same phases are primitive for L and S, and
    length(M_j/π^j L) = length(M_j/π^j S)+length(S/L).
This extends the determinant phase-independence of the instability charge to ramified extensions, not just tame ones. The remaining optimization can be made on S.

## Two phases and a two-coefficient residue bound

Now let F/K be totally ramified quadratic, with each lattice measured over O_F. By a base change arrange that the least descended lattice M_0 containing S is O_F^r. Let β be the Smith exponents of S inside M_0; put u=#{β=0}, v=#{β=1}, w=#{β≥2}, and B=Σβ. The trace-dual different bound gives β_i≤d for every i. Every vector in M_0 is uniquely x+π y with base coefficient vectors x,y. Minimality of M_0 says that the scalar coefficient projections of S generate O_K^r: a base lattice with scalar extension containing S must contain both coefficient vectors of every element. Reduction modulo the base uniformizer is the truncated algebra k[π]/π².

Consequently
    2u+v ≥ r, i.e. w≤u.
A Smith generator with β=0 can contribute at most two base residue directions (its O_F multiples add no new coefficient directions beyond its two coefficients); a generator of valuation one contributes at most one, and one of valuation at least two contributes none. Also πS modulo the base uniformizer has only its π-coefficient, the reduction of S modulo π, of dimension u. Thus the least base hull M_1 of πS is between π²M_0 and M_0 with
    length(M_0/M_1)=2(r−u).
The determinant cost of the odd phase is
    length(M_1/πS)=B+r−2(r−u)=B+2u−r.
The even phase is primitive iff u>0. The odd one is primitive iff u<r: failure of primitivity would mean S⊂M_1, which by minimality of M_0 is equivalent to M_1=M_0. For 0<u<r, both are primitive.

If u≥r/2, the even phase is no worse, and B≤d(r−u)≤d floor(r/2). If u<r/2, use the odd phase; since B≤v+dw, its cost is at most u+(d−1)w≤du≤d floor(r/2). This includes the extreme cases u=0 or r by selecting the primitive phase. Therefore the exact universal inequality is
    length(S/L) ≤ optimal primitive determinant depth
                ≤ length(S/L)+d floor(r/2).

## Sharpness

Take a direct sum of floor(r/2) copies of the stable rank-two lattice O_F(1,π)+π^d O_F(0,1), and append a clean base line if r is odd. The [explicit two phase calculation](https://github.com/eliottcassidy2000/math/blob/2182294c7c49a6513b2225e12f6d1b0db75ba442/research/ramified-marked-projective-descent-trace-different-phase-hull.md) gives cost d in each block for either primitive phase. The direct sum's base hull splits along these base blocks. The extra clean line contributes zero in the even phase, so the minimum attains the stated cap. This corrects the looser coordinatewise bound (r−1)d for the determinant objective while retaining the sharp d bound on an individual Smith direction.

Archive transfer: [phase cuts at a common frame](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [two levels of independent residue support](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [whole Smith registers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). This is ramified local projective descent, not global shtuka gluing.
