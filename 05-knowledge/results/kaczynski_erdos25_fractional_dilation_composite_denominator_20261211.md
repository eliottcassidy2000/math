# All small dilations can be packed for composite rational denominators too

[Gauss's grouped denominator budget](gauss_erdos25_grouped_denominator_fractional_dilation_20261211.md) achieves logarithmic fractional weight for prime denominators and polynomially many numerators. The same gain holds uniformly for **arbitrary composite denominators**: the nonunit multipliers help if their gcd layers are counted separately.

Let v≥2, let R≤v, and write φ=φ(v). There exists a set S of reduced numerators of size at least

    ceil( φ / (1+R² H_R) )

such that the residue sets rS mod v, for r=1,...,R, are pairwise disjoint. Hence the grouped certificate has weight β_v(S)≥H_R, with no factor φ(v)/v lost from discarding nonunit r. For instance R=floor((φ/(1+log φ))^(1/4)) gives |S|≫√φ and β_v(S)≫log φ uniformly as φ→∞.

## The conflict graph knows the gcd of the multiplier

Use the φ units as vertices. A conflict between distinct u,u' occurs if r u≡s u' (mod v) for distinct 1≤r,s≤R. Equality forces gcd(r,v)=gcd(s,v)=g because both numerators are units. Write r=g r',s=g s'; the conflict becomes u'≡(s')^(-1)r'u mod v/g. For fixed u,r,s there are at most g lifts to units modulo v, since an ordinary congruence mod v/g has exactly g residues mod v. If m_g counts multipliers in gcd level g, the graph degree is therefore at most

    Σ_(g|v) g m_g(m_g−1) ≤ R² Σ_(g≤R) 1/g = R² H_R.

Greedy independent sets give the claimed size. One also needs no conflict of a numerator with itself: r u≡s u with a unit and r,s in [1,v] forces r=s. Weights one on the disjoint residue sets are a legal fractional solution. Distinct numerator images under one multiplier may merge, which is harmless: the capacity condition operates on sets, and fixing the multiplier recovers the original integer from its multiplied witness.

The older prime-only separating example can consequently use composite denominators, including squarefree primorial-type choices: within an index, all selected numerators share the same modulus-union width. Choose denominators tending sufficiently fast with φ(v) tending to infinity, choose auxiliary primes of size comparable to i² v/log φ(v) avoiding the denominator prime factors, and partition the other primes into independent reciprocal-divergent banks as in Gauss's construction. For a concrete safe choice take v_i=2^i times a suitably large new odd prime, and auxiliary primes distinct from all those primes and from 2. Here log φ(v) is comparable to log v. The grouped bills are summable, the separate bills diverge, and reciprocal original moduli diverge. All moduli remain coprime to their own denominator.

## The grouping also survives affine fiber reduction

Use the [affine section reduction](kaczynski_erdos25_affine_fiber_denominator_and_shared_cuts_20261211.md) on one fixed fiber n=r+Qk. Before grouping, reduce each numerator and denominator by its own gcd(Q,v r−u). Group the remaining rules that have a common effective denominator b. Their normalized centers c/b lie in the same half-open interval [−r/Q,(1−r)/Q) of length at most one, so the integer numerators c are distinct representatives modulo b. For an active hit choose one witness y=b k−c; it is positive, and k↦y is injective even as c varies in that interval. Multiplying by the fractional dilations gives the same bounded-load argument as in Gauss's proof. Since n≥Q and |c|<b, the harmonic weight differs by at most factor 2 from b/(Q y). Therefore a common centered width δ in k-coordinates is charged at most a constant times

    (b/β_b(S)) · (δ/Q) · H_(b²(X/Q+1))

through X, where S is the set of c modulo b. Activation at the full original row modulus again ensures δ/Q≥1/X whenever the group contributes; hence the normalized harmonic time is uniformly O(log X) for groups with bill below one. Summable grouped bills can therefore be combined with shared prefix cuts for the remaining rows. This is a larger sufficient class, not a proof of unrestricted Erdős #25.

## Exact numerator-aware optimum on unit-subgroup cosets

[Shannon's witness-specific allocation](https://github.com/eliottcassidy2000/math/commit/f44b3f566f44c23468307cff48d0910c8a8b951c) extends to composite v by charging a **maximum per multiplier**, not a sum over its colliding numerators. Give a source numerator u and multiplier r weight w_(r,u). For every target residue z impose

    Σ_r max_(u∈S : −ru≡z mod v) w_(r,u) ≤ 1,

with empty maxima zero. This is a linear program using one auxiliary upper bound for each (r,z). Its objective is to maximize min_u Σ_r w_(r,u)/r. For a particular integer product and multiplier, the integer quotient and hence its numerator residue are unique, even if that multiplier is a zero divisor mod v. Thus these maximum capacities, followed by the same harmonic transport, are valid. They contain the common-weight scheme for all composite v and agree with the prime witness allocation. The optimum is at most H_v, so the summable-bill argument remains valid.

When S is a coset of any subgroup G of the unit group, no witness-aware improvement is possible. Average the weights over multiplying all numerators and target residues by each member of G; the capacities are convex and invariant, and the minimum harmonic return does not decrease. After averaging w_(r,u) is independent of u. The sets r(−S) are exactly the multiplicative G-orbits of target residues, up to their indexing permutation. Thus multipliers in different orbits have disjoint capacity and in each orbit the best weight is one on its least positive representative. In particular the exact optimum, common or aware, is

    Σ_(G-orbits O in Z/v) 1/min_+(O),

where min_+({0})=v. This specializes to H_v for a singleton coset; for the all-unit coset at a prime p the optimum is 1+1/p. In particular the zero multiplier gives full weight per numerator, not capacity divided by the size of the coset.

For v=p^m and G the units equal to 1 mod p^k, 1≤k≤m, the formula simplifies to

    β = p^(−m) + Σ_(j=0)^(m−1) p^(−j) H*_(p^min(k,m−j)),
    H*_Y = Σ_(1≤n≤Y, p∤n) 1/n.

Indeed at valuation j the orbit minima are p^j times the reduced residues modulo p^min(k,m−j). In particular β=k log p+O_p(1) uniformly for k≤m. This follows from H*_(p^k)=(1−1/p)k log p+O_p(1) and a geometric summation; the contribution changing the cutoff k to m−j is O_p(1). It gives logarithmic sharing even for p^(m−k) numerators, e.g. v^(3/4) numerators when k is close to m/4. Hence a large grouped discount is not limited to sets of size about √φ(v).
