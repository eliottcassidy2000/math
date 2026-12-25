# A physical odd-run tariff and sparse near-minimal unequal returns
2026-12-25. Extends [the forced low even valley](https://github.com/eliottcassidy2000/math/commit/aac1d96d363c1a5ad07146d52cc08911086a1fcd) and [the relaxed unequal-clock horizon](https://github.com/eliottcassidy2000/each-problem/commit/cb01aa8d9c532526f59757987d3fda4d7131b722). As in those notes, two adjacent positive starts (x,x+1) have potentially unequal shortcut lengths at most H, both affine slopes >1, and adjacent endpoints. Slopes are unequal. Put θ=log₂3, λ=θ−1, γ=λ/θ. Let m be the minimum even departure site on either leg, and on that leg let τ be its time, a the odd departures before τ, b the even departures from τ onwards.

## An actual odd run cannot stay all odd for its relaxed duration
For a positive odd starting site y, j consecutive odd departures satisfy
    T^j(y)+1=(3/2)^j(y+1),
so 2^j divides y+1 and j≤log₂(y+1). The shifted log height z=log₂(y+1) after that run is at most θ z. An even departure reduces log height (indeed its shifted multiplier is at most 2/3). Split the leg from m onward into odd runs separated by b even departures. There are at most b+1 runs, so the final shifted log height is at most θ^(b+1) log₂(m+1). Both expanding endpoints lie at least x+1, hence
    b ≥ log_θ[ log₂(x+1)/log₂(m+1) ]−1.
This is a physical integer divisibility obstruction absent from the independent-carry extremal envelope.

The same marked valley gives a refined joint tariff. The prefix of length τ has positive affine correction, so τ≥log₂(x/m)+aθ. After m, every even departure u≥m has shifted multiplier at most (1+1/(m+1))/2, whereas every odd departure multiplies by 3/2. Thus
    H ≥ log₂(x/m)+aθ+
        [log₂((x+1)/(m+1)) +(θ−log₂(1+1/(m+1))) b]/λ.
In particular for **bounded m** there is an unavoidable *positive* logarithmic correction to the relaxed minimum: H≥log₂ x/γ + c log log x−O_m(1), with c>0. For the general polynomial upper bound m≤O(H^(κ+1)) from the cited note, the negative log(m) term can outweigh this, and I do not claim a universal improvement of its leading constant. But at horizons within O(log H) of the relaxed minimum the odd-run bound forces b=Ω(log H), while the valley theorem already supplies b=O(log H). So the rising section must contain a genuinely logarithmic number of even interruptions; it cannot be replaced by an all-odd limiting word.

## Sparsity theorem for actual near-minimal contacts
Fix C, and count starts x≤X having some unequal expanding adjacent return with
    H ≤ (log₂ x)/γ + C log₂(2+H).
Then the number of such starts is at most
    exp(O_C((log log(3+X))²)).
Proof: the inequality forces H=O_C(log(3+X)), by the eventual domination of log H by a positive linear function. Write L for a sufficiently large such upper bound. The small-valley theorem gives m≤O(L^(κ+1)); its chronological inequality gives a≤O_C(log(2+L)) for the leg reaching m. Therefore every possible initial site on that leg has an affine inverse representation
    start=(2^τ m−B_w)/3^a
for some τ≤L and binary word w containing ≤C' log(2+L) ones. There are at most polynomially many choices of m,τ, and at most Σ_{j≤C' log(2+L)} binom(L,j) such words at each length. This is exp(O_C((log L)^2)). Each triple (m,τ,w) fixes **at most one** initial site, even without checking the parity cylinder; x is that site or one smaller. This gives the asserted exact counting upper bound including both named legs. It also gives a finite candidate-generation algorithm for a specified near-minimum regime without sweeping every start through X. The theorem applies to actual unequal-clock adjacent returns, not merely a stochastic parity model. It is a sparseness result, not an exclusion: an infinite surviving orbit could live in a sparse set or take substantially longer return horizons.

The [Plasma terminal reserve price](https://github.com/eliottcassidy2000/math/commit/3df662247cf83c09083353f367ac67f214150907) similarly forces zero suffix positions from a literal positive term; here integrality of the odd-run shifted coordinate forces even interruption. The [near-critical clock inverse](https://github.com/eliottcassidy2000/math/commit/46f91dde42ffc9500acfaf77d36195a0cc871c72) prices the fixed-base rotation. The next decisive test is to filter the sparse inverse word list by the companion's actual path, rather than over-optimize independently possible carry values. No global descent claim.
