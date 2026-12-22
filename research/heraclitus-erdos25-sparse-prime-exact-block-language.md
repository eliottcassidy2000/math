# Erdős #25: exact block language despite nonuniform long windows

The [truncated-congruence formulation](https://www.ulam.ai/research/erdos25.pdf) activates a row a mod n only at x≥n. The [benign packet examples](https://github.com/eliottcassidy2000/math/blob/main/research/lagrange-erdos25-benign-packets-defeat-prefix-occupancy.md) separate natural density from large rowwise boundary. A different obstruction is already exact for summably sparse **pairwise coprime prime rows**: positive natural density can coexist with arbitrarily long intervals having no survivor, and the full finite block language is explicit.

## Local language and its natural frequencies

Let P be an infinite sequence of distinct primes with Σ_(p∈P)1/p<∞. For each p choose a residue a_p. Let A be the delayed survivor. Consider an arbitrary prescribed binary word on offsets 0,…,H−1. Write U for the positions required to survive and Z for the positions required to be deleted; let ν_p(V) be the number of distinct residues modulo p represented by a finite offset set V.

1. The natural frequency of a translated block with all sites in V surviving, without restrictions elsewhere, is
```
s(V) = prod_(p∈P) (1−ν_p(V)/p).
```
2. The exact-word frequency is sum_(J⊆Z)(−1)^|J| s(U∪J).
3. The exact word has **positive** frequency iff ν_p(U)<p for every p in P.

For the first assertion, the finite prime product follows from CRT; the finite activation thresholds modify only finitely many starting positions. For x∈[1,X], a late row applied to one offset has at most (X+H)/p possible hits: its progression is counted only from its activation, and at most floor((X+H)/p) terms are available. Thus all omitted rows together cost at most H(X+H)Σ_tail 1/p, uniformly in X. The product passes to the limit. Inclusion–exclusion gives the second formula.

If ν_p(U)=p, every sufficiently late starting position loses at least one demanded survivor. Conversely choose a separate prime p_z>H in P for each z∈Z, and prescribe x≡a_(p_z)−z modulo p_z. These fixed killing primes do not hit the demanded survivor offsets because all offset differences have absolute value <p_z. On that progression the natural density of starts meeting the full word is
```
 [prod_(z∈Z) 1/p_z] · prod_(p∈P outside the chosen set) (1−ν_p(U)/p)  > 0
```
as a subset of all natural starts. More precisely this formula is the density of the **subfamily** with precisely those prescribed congruence conditions and all U surviving; it is a positive lower bound for the whole word. The same finite CRT and tail argument proves the formula; delayed activation at the fixed killing primes removes only finitely many starts. Positivity follows from the absence of zero local factors and reciprocal summability. Thus exact-word support depends only on the allowed prime list, not on the marks a_p, even though the fixed killing subprogressions do depend on the marks.

## The general minimum-window identity

For any delayed row family let S be the closed undelayed survivor in the profinite integers. For a positive integer H the exact minimum number surviving in a length-H interval at arbitrarily large starting positions is
```
min_{x in profinite integers} sum_{j=0}^{H−1} 1_S(x+j).
```
The right side is a minimum because it ranges over a nonempty finite set of integer values (no continuity claim required). Every integer window has at least that count, since delayed activation can only keep extra points. To attain it far out, select one minimizing profinite point. Each of its finitely many deleted offsets lies in some row cylinder. Their translated intersection is a nonempty open cylinder neighborhood of the start. This contains arbitrarily large positive integers past all selected activation thresholds. Their windows kill at least the desired offsets, and the universal lower bound rules out additional losses.

In particular the delayed survivor has **positive lower Banach density iff S has nonempty interior**. A surviving cylinder gives a periodic subset of positive uniform density. Conversely, if S has empty interior then its open complement is dense, and any finite intersection of translated complements is dense and nonempty. Every finite length then has a completely deleted interval arbitrarily far out. Also the upper Banach density is at most μ(S), by uniform periodic bounds from each fixed finite truncation. Whenever the natural density exists and equals μ(S), the upper Banach density equals it, by averaging consecutive blocks. In the sparse-prime model S has empty interior: any fixed cylinder meets a row at a prime coprime to its modulus. Consequently the all-zero word has positive frequency at every fixed length, while global survivor density prod(1−1/p) can be made arbitrarily close to one.

These are exact long-window and frequency statements in the given regime. They do not decide the logarithmic-density question for arbitrary distinct moduli, and they show why a row theorem uniform over every translated interval cannot simply be substituted for natural or logarithmic density.

## Three archive transfers
- [Many Frobenius clocks' valuation-peak test](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/absolute_ghost_many_clock_tame_peak_parity_20261210.md): check local witnesses at their named clocks rather than a total scalar. Here each prime contributes its own forbidden residue count, and a single zero factor can erase the whole prescribed word.
- [The wild Fermat chart and normalized different](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/absolute_fermat_wild_chart_and_different_20261210.md): changing the local coordinate can distinguish generic behavior from one active place. Here the finite killing primes are fixed by an explicit CRT chart before taking the independent tail product.
- [October's aliquot table and row-source uniqueness](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/aliquot_table_untouchable_primes_chains_seven_twentyone_20261026.md): the source of an absent label is not recorded by its marginal frequency. Here we assign private primes to zeros, even though the final admissibility criterion mentions only the surviving positions.
