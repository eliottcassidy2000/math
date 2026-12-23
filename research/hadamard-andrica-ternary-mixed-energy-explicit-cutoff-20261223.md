# Andrica by mixed two-child energy: an explicit ternary certificate eliminating the RH logarithm
23 Dec 2026. Target: prove sqrt(q)-sqrt(p)<1 for consecutive primes. This is a conditional proof with a stated, quantitative moment hypothesis, not a consequence of RH alone. It complements the square/pronic seam and the uniform-tail versus finite-cutoff discussion.

## Exact triangle certificate
Use X=4^k, k>=32, and h=2^(k-1)=sqrt(X)/2, so X=4h². Every p>=2^64 belongs to exactly one block [X,4X). Let θ be the Chebyshev function summing log primes (NOT prime powers). For integer x define the three child deficits

    D_j(x) = (h - [θ(x+jh)-θ(x+(j-1)h)])_+,  j=1,2,3.

They lie in [0,h]. The parent covers the three disjoint children. Mark the triangle of child pairs with the nonnegative product

    E(x)=D_1²D_2² + D_1²D_3² + D_2²D_3².

The readout uses no marginal fourth moments: only products of second moments on distinct children. The parent charge and its three child-pair charges are a discrete 3+1 register. Empty parent forces exactly 3h^4; no sign cancellation is possible.

**Finite and infinite theorem.** For each k>=32, write

    M_k=sum_{x=X}^{4X+h} E(x).

If M_k < 3(h+1)h^4, no Andrica counterexample starts in [X,4X). Consequently the explicit mixed-shore hypothesis

    M_k <= 100000 X h² (log(5X))²     for every k>=32

implies all of Andrica, using Visser's reported verified range p<2^64 (https://arxiv.org/abs/1812.02762).

Proof: a counterexample p<q has g=q-p>2sqrt(p)+1>=4h+1. For each integer x=p,...,p+h, every child is inside (p,q), so E(x)=3h^4. All these x belong to the summation range. This supplies the finite lower bound, independent of RH, sieve, sampling, or any stochastic assumptions. For the displayed moment hypothesis, divide by Xh² and use X=4h². The forbidden threshold becomes 3(h+1)/4. At k=32, h=2^31 and log(5X)=log5+64log2<46. Thus 100000*46²=211600000 < 3*2^31/4=1610612736. The ratio h/log²(5X) strictly increases thereafter, since differentiating its logarithm in k gives log2 - 2log4/(log5+k log4)>0. Therefore all dyadic blocks satisfy the certificate. The strict integer boundary is safely below the known verified range. QED.

This is weaker in its local observable than assuming a uniform fourth moment of individual intervals. For example a stationary cyclic deficit field with isolated nonzero excursions and at least two empty positions between them has these three-shore cross products identically zero even if its marginal fourth moment is huge. However it is still a substantial arithmetic conjecture for actual primes; isolated spikes in abstract fields do not establish it for θ. The key condition is precisely that disjoint child energies do not cluster sufficiently to support an empty parent for an entire run of h+1 starting points.

## How the log disappears
Classical RH short interval results give length O(sqrt(x) log x), not length O(sqrt(x)). See Grenié, Molteni, Perelli, *Primes and prime ideals in short intervals*, https://doi.org/10.1112/S0025579316000310. A second-moment cost of the form Xh log^A X is at the same power X^(3/2) as a single square-root-scale prime gap's persistent deficit. The mixed squared statistic has upper scale Xh² log² X, whereas a gap forces h⁵. Their powers differ by sqrt(X). This extra power absorbs logs; no arbitrary manipulation of log factors.

A general variant: for integer h<=g-1 and r>0, the total of (h-[θ(x+h)-θ(x)])_+^r over consecutive integer starts is at least (g-h)h^r on a gap g. This yields maximum-gap exponent 2/(r+2) from the conjectured X h^(r/2) polylog bound, optimizing h at a fixed fraction of g. At r=2 the exponent is exactly 1/2 but with logs; at r=3 it becomes 2/5; at r=4 1/3. These are moment conditions, not proved general bounds. Montgomery–Soundararajan's *Primes in short intervals* (https://arxiv.org/abs/math/0409258) predicts normal moment scales in a wide range; its restricted proved moment range must not be substituted for the conjecture. The mixed triangle gate above needs just a pair-of-energies moment at the one boundary scale, not all moments or all h.

An alternative simple global conditional check: if g(p)<=C(log p)^2 at every p>=2^64, even C=4,000,000 suffices, since at 2^64, log p<44.4 and 4,000,000*(44.4)^2<2*2^32; sqrt(p)/(log p)^2 increases once log p>4. Ordinary asymptotic Cramér with an unspecified cutoff proves only eventual Andrica and cannot certify the remaining finite gap. This explicit C follows only from the stated uniform condition.

## Three source-first archive transfers
* [Cold-gap signed affine sieve line weights](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cold-prime-gap-word-affine-sieve-weights.md): distinguish fixed signed word probabilities from actual adjacent-prime statements. Here do not replace an empty child by a product of independent prime probabilities.
* [Controlled fourth moment vs odd-count bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/controlled-fourth-moment-versus-odd-count-bank.md): subtract familiar lower information before requesting a higher read. Instead of the whole fourth moment use just three cross-energy entries, which a parent hole necessarily forces.
* [Sierpiński packet / marked boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dec21-sierpinski-paper-packet-relational-certificate-dictionary.md): cover and transfer carry at shared boundaries. The parent plus its three disjoint children is a literal finite rooted split, and the persistently empty run is the analogue of the first-hit Gilbreath boundary. The earlier graph-isomorphism anchor signature argument likewise distinguishes a probabilistic bound from verification of every case; the moment gate is quantitative enough to exclude even one gap.

Next research: prove the cross-energy bound without full fourth-moment asymptotics. Target the three mixed products at offsets h and 2h by centered four-prime correlations, not every quadruple. Any bound o(X^(5/2)) for this single triangle gives eventual Andrica; the explicit bound above supplies a finite cutoff. No claim that pair correlation, ordinary RH, or the sieve weights alone imply that bound. 
