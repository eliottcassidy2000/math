# Fermat packets of primitive right triangles and the Moore filter

This follows the [Fermat path-fibre construction](https://github.com/eliottcassidy2000/math/commit/22a9ba89ffdb251e80b0ff5c4d1f3bb65864cf5e). There are two different uses of a Fermat number: as an **odd leg** and as a **hypotenuse**. Their intersection is not speculative: it has a four-element classification that does not assume there are only five Fermat primes.

## 1. Split the odd leg, not the angle

For a fixed positive odd leg t>1, every primitive right triangle, with its even leg b and hypotenuse c, is uniquely
    t=uv, b=(v²−u²)/2, c=(v²+u²)/2,
with u<v coprime positive odd integers. Indeed c+b and c−b are coprime odd numbers with product t², so they are squares. Conversely these formulas give a primitive triple; the Euclidean parameters are (v+u)/2 and (v−u)/2. The half-angle tangent for the angle opposite t is u/v.

The number of triples is 2^(omega(t)−1): send each whole prime power of t to one of two factors and quotient by exchanging the factors. The one-shorter rail c−b=1 is precisely u=1, so its entry is (t,(t²−1)/2,(t²+1)/2). Every odd prime gives exactly one triangle with that odd leg. In particular:

| t | b | c | Moore degree suggested by this rail |
|---:|---:|---:|---:|
| 3 | 4 | 5 | 3 |
| 5 | 12 | 13 | 7 |
| 15 | 112 | 113 | 57 |
| 17 | 144 | 145 | 73 (excluded) |
| 257 | 33024 | 33025 | 16513 (excluded) |
| 65537 | 2147549184 | 2147549185 | 1073774593 (excluded) |

For t=15 the second split 3·5 gives (15,8,17). For t=21, the previously studied splits 1·21 and 3·7 give (21,220,221) and (21,20,29); only the first lives on the one-shorter rail. For the first composite Fermat number F_5=641·6700417, there are two primitive triples with odd leg F_5, including the extra split (u,v)=(641,6700417), giving (4294967297,22447793781504,22447794192385). This is a split of an odd leg, not a representation of F_5 as a sum of squares.

## 2. The Moore graph forces t to divide 15

For a diameter-two Moore graph of degree d, the number of vertices is d²+1 and adjacency satisfies A²+A−(d−1)I=J. On the orthogonal complement of the constants its two eigenvalues are (−1±sqrt(4d−3))/2. If the root is irrational, conjugate multiplicities coincide; trace zero then gives d−d²/2=0, yielding d=2 among d≥2. This is C_5; other odd cycles are degree-two Moore graphs at their own larger diameters.

Otherwise write t=sqrt(4d−3) odd. Then b=2d−2 and c=2d−1 form the one-shorter Pythagorean triple. If m_+,m_− are the two eigenvalue multiplicities,
    m_++m_−=d²,       t(m_+−m_−)=d(d−2).
But 16d(d−2)=(t²+3)(t²−5)≡−15 (mod t). Hence t divides 15. Conversely each odd t>1 dividing 15 passes this integer-multiplicity test (the sum and difference are both odd). The corresponding degrees and multiplicities are (3;5,4), (7;28,21), (57;1729,1520). The 3-prime contribution is in d and the 5-prime contribution is in d−2, since d,d−2 are coprime. Thus 15 uses both local factors, rather than being another individual Fermat prime.

The Petersen and Hoffman–Singleton graphs realize the first two cases. The last case is only spectrally feasible; see [Brouwer's audit of the attempted nonexistence proof](https://aeb.win.tue.nl/preprints/3250.pdf). In particular this argument neither constructs nor rules out degree 57. The unrelated Chan–Pak basis gaps 7 and 21 cannot be recovered by asking which t fail this divisibility test: most odd t fail, including 17 and 257, and those last two are actual tournament path counts.

## 3. The three-colour Fermat space and two different finite families

For each of the five known Fermat primes 3,5,17,257,65537, choose unused, in u, or in v. Discard all-unused and identify (u,v) with (v,u). This gives (3^5−1)/2=121 different primitive triangles. More finely, using r primes gives binom(5,r)·2^(r−1) triangles. Exactly 31 have c−b=1, one for each nonempty prime support. By Gauss–Wantzel the odd leg of every triangle is a constructible polygon size, as is either factor exceeding one. It is also a Hamiltonian path count: the one-chord tournament realizes each prime factor, and ordered join multiplies these counts. This is a three-state refinement of the old 32 binary subset products.

One can instead place a product of the known Fermat primes on the hypotenuse. For a primitive triangle, c has no prime factor congruent to 3 mod 4, since a²+b²=0 modulo such a prime forces both coordinates zero. So 3 is excluded. For a product of r of the other four primes there are exactly 2^(r−1) primitive triangles, by choosing one of the two conjugate Gaussian prime factors above each prime, modulo overall conjugation and units. Thus this is a **40-triangle** family, not the 121-triangle family in reverse.

For a Fermat prime F_j with j≥1 the hypotenuse triangle is unique, explicitly
    (F_j−2, 2 sqrt(F_j−1), F_j).
Use Euclidean parameters sqrt(F_j−1), 1. In the odd-leg coordinates this is the split (F_(j−1)−2, F_(j−1)) of F_j−2. It recovers precisely the two-apart pair of tournament path counts from the earlier ordered-join versus one-chord recursion.

## 4. Exact global intersection, even allowing hypothetical later Fermat primes

**Theorem.** The only primitive positive right triangles whose odd leg and hypotenuse are both constructible polygon sizes are
    (3,4,5), (15,8,17), (255,32,257), (65535,512,65537).
Their even legs happen to be powers of two, so these are also exactly the primitive triples with all three side lengths constructible.

Proof. By [Gauss–Wantzel](https://www.math.ucla.edu/~rse/algebra_book.pdf), each odd constructible size is a product of distinct Fermat primes. Let P=F_j be the largest Fermat prime supporting the odd leg t=uv with u<v. The product of all earlier Fermat **numbers** is P−2, so P must be on the larger side v=Pw, and u,w are each at most P−2. Put Q=F_(j+1)=P(P−2)+2. Then
    P²/2 < c ≤ (Q−2)²/2 + (P−2)²/2 < F_(j+2).
For the last inequality one can use u<v≤Q−2, which gives c<(Q−2)² < (Q−1)²+1. Since c is coprime to t, P cannot divide c. The product of all earlier possible Fermat prime factors is at most P−2, less than c. Thus Q must be prime and divide c; all later Fermat numbers exceed c. Now the only square roots of −1 modulo Q are ±(P−1), since Q=(P−1)²+1. Hence
    Pw ≡ ±(P−1)u (mod Q).
Both sides before taking the sign are positive and strictly less than Q. With the plus sign this would force equality, impossible by reduction modulo P. With the minus sign their sum must equal Q; reduction modulo P gives u≡−2 (mod P). Therefore u=P−2 and w=1. In particular c=Q and b=2(P−1).

Conversely this split works whenever P,Q and all the earlier Fermat numbers are prime. The condition on earlier numbers is necessary: if an earlier Fermat number were composite, none of its factors could be another Fermat prime (Fermat numbers are pairwise coprime). Since F_5 is composite, no later prime can create another bridge. No open assertion about the infinitude of Fermat primes is used. See [Conrad's Fermat-number notes](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf) for the elementary Fermat identities and factorization.

As a result the Moore entries make a strictly graded pattern on the canonical rail: (3,4,5) has three constructible lengths; (5,12,13) has two; (15,112,113) has only the odd leg, because 112=16·7 and 113 is not a Fermat prime. The alternative split (15,8,17) restores constructibility but has c−b=9, so it does not supply the Moore eigenvalue-to-side equation.

## 5. Checks for even legs and a replayable census

For a single Fermat prime P=1+2^(2^j), the even leg of the one-shorter triangle is 2^(2^j)·(1+2^(2^j−1)). Only j=0,1 give a constructible even leg. For j≥2 the odd factor exceeds 3 and no Fermat prime F_i with i≥1 can divide it: 2 has order 2^(i+1) modulo F_i, and an odd exponent cannot produce −1. Thus no such factor could be an allowable squarefree Fermat product.

Among the original 121 triangles, there are exactly six with a constructible even leg: the four bridge triangles, (5,12,13), and (4294967295,131072,4294967297). The last is the first failed bridge on its hypotenuse, with both legs still constructible. The finite check below additionally verifies the four-way overlap. Every side is below F_6, since c is at most 9223372032559808513, so no unknown Fermat prime can affect this check.

    from itertools import product
    P = [3, 5, 17, 257, 65537]
    sizes = {1}
    for p in P:
        sizes |= {a*p for a in sizes}
    def constructible(x):
        while x % 2 == 0:
            x //= 2
        return x in sizes
    triangles = []
    for addr in product(range(3), repeat=5):
        u = v = 1
        for p, i in zip(P, addr):
            if i == 1: u *= p
            if i == 2: v *= p
        if u >= v: continue
        triangles.append((u*v, (v*v-u*u)//2, (v*v+u*u)//2))
    assert len(set(triangles)) == 121
    assert {x for x in triangles if constructible(x[2])} == {
        (3,4,5), (15,8,17), (255,32,257), (65535,512,65537)}
    assert {x for x in triangles if constructible(x[1])} == {
        (3,4,5), (15,8,17), (255,32,257), (65535,512,65537),
        (5,12,13), (4294967295,131072,4294967297)}
