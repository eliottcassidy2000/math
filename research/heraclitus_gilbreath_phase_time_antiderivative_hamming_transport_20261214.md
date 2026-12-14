# Mixed Gilbreath phases carry temporal length as well as width

[Gauss's phase-footprint lemma](https://github.com/eliottcassidy2000/math/commit/fe6536fb2475c5f42ab0e75b28b07359cf5f7780) bounds how many prime-sign phase chains need repair. A different invariant bounds how *much* of each chain can need repair. Two faults on the same chain only cost the space between them if they close one pulse.

Use an input sign block x of length M>D indexed from 0, Q a monic divisor of 1+S^D over F₂, q=deg Q, R=(1+S^D)/Q, W=|supp R|. The output y=Q(S)x is observed on 0≤i<M−q. Allow an arbitrary D-periodic output prediction c, with a separate bit in each phase. Set e=y+c on that aperture.

## A finite antiderivative transport

Solve z[i+D]+z[i]=e[i] on the output aperture, letting z have length M−q+D. Let A_D(e) be the smallest Hamming weight of such a z. Compute it exactly by cumulative XOR separately in each phase and keep the lighter of the two possible initial bits. Equivalently, on a chain of L+1 vertices with fault links at k₁<…<k_t, let ℓ₀,…,ℓ_t be the successive vertex-run lengths cut at exactly these links. The contribution is the minimum of the sum of even-indexed ℓ and the sum of odd-indexed ℓ (a fault-free chain contributes zero).

Take a minimizer and repair the input as x'=x+R(S)z, restricted to the M input positions. This is well typed: deg R=D−q, so even the last repair uses available z coordinates. For 0≤i<M−D,
```
x'[i+D]+x'[i]
 = (R y)[i] + (R e)[i] = (R c)[i].
```
The right side is D-periodic, so x' restricts an ordinary 2D-periodic template (pick one initial bit per phase and extend using its named twist). A nonzero z coordinate can touch at most W input coordinates under R. Consequently
```
distance(x, 2D-periodic templates) ≤ W · A_D(e).
```
No prime estimate is used in this direction. The direct mixed-phase footprint and this temporal estimate may both be used, taking their minimum.

For the dyadic row h=D−1, Q=1+S^D and R=1 in the prime-sign convention. The bound then is equality for a fixed predicted twist c, if the left side is distance to templates of that twist. Minimizing over c gives exact equality for distance to all ordinary 2D-periodic templates. To see the reverse, subtract any such template from x itself: the correction is exactly an admissible z. Thus the temporal cost is not a relaxation at this row.

## Actual prime signs and the short-pulse obstruction

Insert the same suffix-robust prime-sign Hamming lower bound B used in Gauss's proof on a qualifying band. For **every** choice of c,
```
A_D(y+c) ≥ B/W.
```
This excludes more than choosing a small set of bad phases. For instance suppose on each output phase chain you can realize the faults as disjoint pairs at chain-link distance at most b, plus singles within b vertices of an end. Each pair is the discrete derivative of an interval indicator of length at most b; each boundary single is the derivative of a prefix or suffix of length at most b. Add these indicators modulo two. If there are E fault links in all, this realizes an antiderivative of weight at most bE (overlap only helps). Thus bE ≥ B/W even if the phases carrying faults are all different. Conversely a synthetic tape with many phases, each carrying one adjacent cancelling pair in its shift comparison, can have temporal cost just one per such phase. Phase count alone does not capture this time geometry.

The statement holds on the same windows and with exactly the same analytic assumptions as the inserted prime-sign Hamming estimate: it does not give a uniform short-band estimate, a spacing theorem for the prime defects, or an odd-height bound. It provides a concrete additional test for a proposed wall pattern: isolated links near the window edge or tightly paired interior links must pay for their total temporal footprint.
