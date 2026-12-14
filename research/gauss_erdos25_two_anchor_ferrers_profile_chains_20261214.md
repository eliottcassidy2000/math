# Erdős #25 with two genuinely different primewise anchors and ordered row profiles

[Problem #25](https://www.erdosproblems.com/25) allows one residue for each physical modulus m and activates it at n≥m. [Erdős's summable exceptional-prime screens](https://github.com/eliottcassidy2000/math/commit/83dddd4a221e2f5ae771e1bb30e963dd715cec99) allow departure from finitely many integer anchors on small protected screens. The following class allows two different first-digit anchors on prime sets whose reciprocal sums both diverge.

Partition the primes into disjoint banks P and Q. Fix integers a,b. A rule is indexed by a pair (u,v), where all prime divisors of u are in P, all prime divisors of v are in Q, and its physical modulus is uv. The residue is specified by u|(n−a) and v|(n−b). There is at most one rule per physical modulus automatically. For each u, let B_u be the union, in the Q-coordinate product of p-adic integers, of all corresponding v-divisibility cylinders centered at b. The family of B_u is the row-profile order.

**Theorem.** If these profiles split into a finite number w of inclusion chains (inclusion modulo Haar-null sets suffices), then the activated union has logarithmic density equal to the Haar mass of the unactivated union. More precisely, for each integer L≥1 the unactivated union admits a majorant made of at most wL rectangles, each factor an arbitrary shifted set of multiples on its own prime bank. The majorant has Haar excess at most w/L. The same bound, measured in the full Haar probability, applies after intersection with any fixed periodic chart. An equivalent order hypothesis is finite width by finite Dilworth plus compactness for the countable profile order, but no chain-cover theorem is needed if a decomposition is given.

### A chain admits a finite upper staircase

Start with one chain. Put each u into the mass bin j/L≤μ_Q(B_u)<(j+1)/L (include mass one in the last bin). Let A_j be the union of the u-divisibility cylinders centered at a for the u in bin j, and C_j the union of their B_u profiles. Then

    U ⊆ V := union over j of A_j × C_j .

If x lies in any A_j, take the highest bin j meeting x. Profiles in strictly lower mass bins are contained modulo null sets in every higher-bin profile; countability lets us use one common null set. Thus V_x equals C_j modulo null sets. Since the bin is a chain, μ_Q(C_j)=sup_{u in j} μ_Q(B_u)≤(j+1)/L. The true section U_x contains at least one profile in that bin, so μ_Q(V_x minus U_x)≤1/L. This uses neither a least profile nor a greatest one. Integrate in x under the product Haar measure. If there are w chains take the union of their majorants and sum the errors.

### Transfer the majorant to actual activated counts

Every A_j and C_j is an arbitrary shifted multiples union. Such a union can be approximated by finite subunions with both Haar error and upper logarithmic-density error as small as desired, by the [Davenport–Erdős theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf) or Erdős's recent conditioning proof. Shifting the center by a fixed integer does not change the harmonic limit: apart from finitely many terms, the change in weights is absolutely summable. The same approach works for rational anchors on their respective banks, excluding primes that divide the corresponding denominator, or charting off those primes when their exponents are bounded. For anchor a/b the marginal test is u|(bn−a); pull back finite multiples approximations along bn−a, and bound the harmonic error by b times that on the image interval plus a summable error. This imports [Euclid's rational-anchor adjustment](https://github.com/eliottcassidy2000/abstract-structures/commit/94aa972db8e18a91c6dba5b41df6a25763885653) without applying a single global anchor. Finite Boolean combinations of these factors and periodic charts consequently have the expected logarithmic density, by bounding all missed sets by the sum of their marginal errors. In particular the majorant V works for actual integers even though the shifted arithmetic factors are not assumed independent there.

Every activated hit is in the unactivated majorant. For the lower bound take ever larger finite subcollections of the genuine rules: activation of finitely many rules changes only finitely many hits, and their Haar measures increase to μ(U). Let L tend to infinity to identify both limits. Making the same comparisons inside a fixed residue chart gives localization. One can also use countably many chains if the union of left factors belonging to all but the first J chains has Haar mass tending to zero as J→∞; the shifted-multiples theorem controls that tail directly. Bounded extra CRT decorations on a fixed finite prime bank can be handled chart by chart, provided the profiles of the surviving two-bank pairs satisfy the same hypothesis in each chart.

### Example outside the summable phase-screen criterion

Take a=0 and b=1. For every p≡1 mod 4 and q≡3 mod 4 with q≠3 and q≤p, take the modulus 6pq and require n≡0 mod 2p and n≡1 mod 3q. The row profiles at u=2p are nested by p. Both prime banks have divergent prime reciprocal sums. Their independence in the Haar model shows that almost every x in the chart n≡0 mod 2, n≡1 mod 3 has infinitely many eligible p and q, so has some pair with q≤p. The exact logarithmic hit density is therefore 1/6.

This board cannot have the summable prime-local screen description with any *finite* integer anchor set. At a prime used to exponent one, making it exceptional requires a screen of width at least 1/p. Thus all primes at which this happens, apart from finitely many fixed decorations, would form a reciprocal-summable set. Select large eligible p,q outside this set and with q≤p. Every proposed anchor c for the resulting rule would need c≡0 mod p and c≡1 mod q. Taking both primes beyond all |c| and |c−1| forces c=0 and c=1, contradiction. The same contradiction holds for finitely many rational anchors by taking p,q larger than all denominators and the numerators of c and c−1. In particular the example uses a profinite coherent center, but not an almost-everywhere single integer phase in the summable-screen sense.

### Exact finite bracketing replay

For a finite grid with three P-bits and four Q-bits, a row may be any union of the four principal bit cylinders. The following replays every triple of such rows, assigns each to its own chain if no merge is possible, and checks the quantified outer bracket pointwise on all P-states. The proof above handles genuine prime marginals and infinitely many rules.

```python
from itertools import product
checks=0
for masks in product(range(16),repeat=3):
    profiles=[{y for y in range(16) if y&m} for m in masks]
    chains=[]
    for i,T in enumerate(profiles):
        for C in chains:
            if all(T<=profiles[j] or profiles[j]<=T for j in C):
                C.append(i); break
        else: chains.append([i])
    for L in range(2,7):
        rects=[]
        for C in chains:
            bins={}
            for j in C:
                k=min(L-1,len(profiles[j])*L//16)
                bins.setdefault(k,[]).append(j)
            for J in bins.values():
                rects.append((sum(1<<j for j in J),
                              set().union(*(profiles[j] for j in J))))
        for x in range(8):
            true=set().union(*(profiles[j] for j in range(3) if x>>j&1))
            upper=set().union(*(Y for X,Y in rects if x&X))
            assert true<=upper
            assert L*(len(upper)-len(true))<=16*len(chains)
            checks+=1
assert checks==163840
```

**Open step.** General coherently translated boards can have genuinely incomparable profiles and no thin left tail. This theorem neither proves that they can be arranged into finitely many chains nor supplies the unrestricted activated Abel limit.
