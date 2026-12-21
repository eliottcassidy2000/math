# Read tournament counts from a type-A arrangement and an odd-divisor register

The classical Davis/Burnside formula is not new. The useful refinements here are a local growth rule, its exact linear-state cost, a sharp finite failure of prime-power pooling, and a level-11 specialization in the same twelve-vertex sign arrangement.

## The diagram counts the slots, not the signs

The positive roots of type A_(n−1) are e_i−e_j for i<j. Choosing a sign on each root is precisely choosing a tournament. Reflections act by relabeling, including reversing the sign when a positive root becomes negative; thus A000568 is the number of Weyl orbits of **all** sign choices. The actual chambers are only the transitive tournaments: a vector in a chamber assigns the signs from one total ordering of its coordinates. They form one Weyl orbit. This is a root-arrangement construction, not the claim that the oriented complete graph is a Dynkin quiver.

For a permutation with an even cycle, the half-turn of that cycle exchanges an opposing pair and no orientation is fixed. For odd cycles with multiplicities m_a, the number of free signs is
```
E(m) = (m^T G m − Σ_a m_a)/2,     G_ab = gcd(a,b).
```
Within one a-cycle there are (a−1)/2 signs (circular distances), and between cycles of lengths a,b there are gcd(a,b) signs (relative positions). The orbit count is the sum of W(m)=2^E(m)/∏_a a^(m_a)m_a! over odd cycle multisets of weight n; the denominator is the permutation centralizer order. See [Davis's formula on OEIS](https://oeis.org/A000568) and [the repository's exact Burnside replay](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/04-computation/a000568_exact_burnside.py).

## A growth rule, and what it must remember

Keep a register c_d=Σ_{d|a} m_a for every odd divisor d up to the cycle length cutoff. Appending an odd b-cycle increments precisely the slots d|b and gives
```
E(m+e_b)−E(m) = (b−1)/2 + Σ_{d|b} φ(d)c_d.
W(m+e_b)/W(m) = 2^((b−1)/2 + Σ_{d|b} φ(d)c_d) / [b(m_b+1)].
```
The update follows from Σ_{d|gcd(a,b)}φ(d)=gcd(a,b). Grow cycles in nondecreasing order to keep one construction per multiset. At n=4 two ledgers contribute 64/24 and 4/3, giving 4. At n=5 the three terms are 1024/120, 16/6 and 4/5, giving 12. Exact integer replay verifies n=0,…,14 against the published sequence. This reads counts without constructing any tournaments, not without arithmetic.

Sharp rank in the linear-state model: for all r odd lengths at most M, the all-probes matrix G factors as Z diag(φ(d)) Z^T with Z_(a,d)=1[d|a]. In natural order Z is unit lower triangular. Therefore G has rank r and determinant ∏ φ(d). Even if total size N≥M is supplied, the possible inputs [a]+[1]^(N−a), compared with [1]^N, have independent differences e_a−a e_1 for a>1. Thus any rational-linear state decoding all append exponents at a fixed supplied size must have at least r−1 coordinates. This does not rule out nonlinear encodings. A fixed finite constant-weight Dynkin walk model for the counts themselves is also impossible: a fixed matrix yields at most exponential growth, whereas A000568(n)≥2^(n(n−1)/2)/n!.

Prime-power-only pooling fails first at **48** in the tested model (include total size and c_1, all prime powers separately). The types [1,5,21,21] and [3,3,7,35] each have four cycles and identical prime-power counts, but have E=48 and 36. Appending a 21-cycle sees 44 versus 20 cross-sign slots. The joint divisibility of 3 and 7 cannot be read from their separate marginals. Exhaustive replay below certifies the minimal size, not just a collision:
```python
from math import gcd

def parts(n, lo=1):
    if n == 0:
        yield ()
    for a in range(lo, n+1, 2):
        for t in parts(n-a, a):
            yield (a,) + t

for n in range(1, 49):
    powers = [1]
    for p in range(3, n+1, 2):
        if any(p % j == 0 for j in range(2, p) if j*j <= p):
            continue
        q = p
        while q <= n:
            powers.append(q)
            q *= p
    seen = {}
    hit = None
    for s in parts(n):
        k = tuple(sum(a % q == 0 for a in s) for q in powers)
        if k in seen:
            hit = (seen[k], s)
            break
        seen[k] = s
    assert (hit is None) == (n < 48)
    if hit:
        assert hit == ((1,5,21,21),(3,3,7,35))
        E = lambda t: sum((a-1)//2 for a in t) + sum(
            gcd(a,b) for i,a in enumerate(t) for b in t[:i])
        assert tuple(map(E, hit)) == (48,36)
```

## Exact level 11 specialization: use the dessin action, not an equality of coefficients

The [older level-11 dessin note](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/05-knowledge/results/level11_dessin_golden_torsion_20261005.md) supplies the projective-line action of PSL₂(F₁₁) and the marked Paley model. On the twelve labels (∞ included), use S(z)=−1/z, T(z)=z+1. The levels of the same A₁₁ sign register now read:
- S has type 2^6: zero fixed orientations.
- ST has type 3^4: 22 free signs, so 2^22 fixed orientations.
- T has type 11·1: 6 free signs, so 64 fixed orientations.

Full group replay: with labels 0,…,10,∞, start at the identity, repeatedly left-compose by S and T, and deduplicate the twelve-image tuples. Sort the cycle lengths for each of the 660 tuples. The histogram is 1^12:1, 2^6:55, 3^4:110, 5²1²:264, 6²:110, 11·1:120. Directly applying the same Weyl/Burnside read gives **111,798,448,932,278,656** orbits under this subgroup, not A000568(12) = 154,108,311,168 under all relabelings. Fixing ∞ geometrically reduces the group to the 55-element affine stabilizer; in the twelve-label arrangement it fixes four orientations, since there is one unordered-pair orbit on the affine points and one on the ∞-spokes. These are the two Paley orientations with either direction on the spokes. Individual permutations having fixed orientations is different from the full group preserving one.

The arithmetic connection here is through the normalized differential of X₀(11) and its known [level-11 newform](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/); its coefficients are not the orbit counts. A second, local check uses E:y²+y=x³−x² from the [55-tower note](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/05-knowledge/results/micro_macro_descent_atlas_20261205/LEVEL-11-FROBENIUS-AND-THE-FIFTY-FIVE-TOWER.md). At a good odd p the three nonzero 2-torsion labels are roots of 4x³−4x²+1 with discriminant −176. The tournament count fixed by Frobenius on this three-label register is 2 if a_p is odd, 8 if a_p is even and (−11/p)=+1, and 0 otherwise. Indeed, odd trace mod 2 is the 3-cycle case and the discriminant gives permutation sign; the three cycle types give 2,8,0. Examples p=3,7 give 2,0 directly from a₃=−1,a₇=−2. This is a forward finite read, not a formula for a_p or a global arithmetic rank result.

## Three distinct archive lenses

1. [March's Dynkin/quiver session](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/04-computation/quiver_dynkin_tournament.py): keep the type-A reflections, not the complete graph as a quiver.
2. [October's level-11 dessin session](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/05-knowledge/results/level11_dessin_golden_torsion_20261005.md): use degree twelve and the marked stabilizer, not the nearby exceptional degree-eleven action.
3. [October's C₃-hypergraph modular-tree sessions](https://github.com/eliottcassidy2000/math/blob/cfcc2cc550c421d6f594604a7038bac238ac4e8a/05-knowledge/results/a000568_intransitivity_families_20261026/INTRANSITIVITY.md): a cyclic-deck fiber acts by independent flips/permutations of tree nodes. It is a different quotient. In particular, the retracted unmarked Aut claim is not needed for the divisor register.
