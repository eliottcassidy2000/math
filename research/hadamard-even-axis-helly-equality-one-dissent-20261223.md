# Parity defect at equality: exactly one dissenting color allowed (pass 136)

Directory 000075: operational technology excluded. Independent extension of [all coprime threshold](https://github.com/eliottcassidy2000/math/commit/4bbd9be5fb45622523b4be1142e4701f30f7f0b4) and [odd equality theorem](https://github.com/eliottcassidy2000/math/commit/0f75426c5c9b86858c980b204f0df8f703d88ef5). For k>=3 pairwise coprime orders with one even, put h_i=floor(d_i/2), H=sum h_i. The support of EVERY first-failure word, after common baseline normalization, is still a connected axis tree, with one selected line in each direction and h_i+1 nonzero sites per line, total H+1. The only change is the color law: each odd line is monochromatic on its nonzero sites, while the even line may have ONE dissenting occupied color. Its occupied sites determine all colors along the connected odd branches. For a binary alphabet this is no extra freedom.

Proof. At t=H the quotient guards from pass135 continue to hold: in the exceptional small r cases the bounds on B stay <=1 (2,3), <=2 (r=5,k=4) or <=2 (r=7,k=5). The largest two axes s,r still produce initial component-ledger upper bound H_remaining+1 if both odd, or H_remaining+3/2 if one even. Correction F=[(b−1)(s−2)+(u−1)(r−2)]/2−beta is strictly positive when b>1 or u>1; in the half-integral case it is strictly greater than 1/2 (if b>1 use s>=5; if b=1,u>1 use r>=4 since r=3 with a largest even and a smaller coprime axis is impossible). Integrality and final nonempty component force b=u=1. Every remaining axis consumes exactly h_i+1 black sites along its selected line; all additions are accounted and the union is connected, as in the odd equality proof.

Let k_s,k_r be numbers of nonzero sites on initial two lines, and delta=wt(W)−H>0. From initial ledger equality there are nonnegative integer slacks eps_s=H−(A+D), eps_r=2 k_r−r−delta satisfying

    delta=2 k_s−s−eps_s=2 k_r−r−eps_r,
    eps_s+eps_r=0 if s,r odd, and =1 if one even.

This is obtained by substituting exact remaining ledger H_remaining+1 into the initial addition-and-component equation. If an axis outside s,r is odd, it has minimal positive occupancy and saving at most1, so delta<=1 (no other parallel line meets the union at more than one site, by the connected-distinct-direction argument). If the only remaining axis is even, then both s,r are odd, eps=0, and delta is odd and <=2; again delta=1. Thus k_s,k_r=h_s+1,h_r+1; the epsilon is exactly one at the even initial direction if present. All support claims follow.

For each odd line there are h+1 nonzero sites and h zeros; to save delta=1 over zero all h+1 must have same nonzero symbol. For the sole even line there are h+1 nonzero sites and h−1 zeros; to save >=1 the largest nonzero color multiplicity must be >=h. Thus at most one dissenter. Conversely these conditions give each individual distance <=H, common distance H+1. Colors propagate through the actual connected junctions; each component after deleting even line attaches at one even-line site and has determined uniform nonzero symbol.

## Enumeration
Support count in a product block continues exactly the weighted Prüfer formula, now using h_i=floor(d_i/2):

    P*(H+1)^(k−2)*product_i binom(d_i−1,h_i).

Let a alphabet size, l=h_even+1. For each support, number of nonzero colorings is
- (a−1)^2 if d_even=2 (two sites independently choose a nonzero symbol),
- (a−1)*(1+l*(a−2)) if d_even>=4 (unique primary symbol, optional distinct one-site dissent).
There is no further branch factor, because every odd line's color is inherited from one marked even-line site. For full tape multiply by (n/P)*a^(n/P) baseline and exceptional-block choices. Supports are translation-free as before. Example axes2,3,5 give H=4, P=30 and support orbit count (5)*binom(1,1)*binom(2,1)*binom(4,2)=60. In alphabet3 each support has four possible nonzero colorings rather than two, by two independent even-site colors.

## Atlas roots
- [Bott free gluing versus best nonfree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bott-free-pairwise-helly-and-first-nonfree-hole.md): one local residual can survive aggregate compatibility.
- [Antipodal CRT parity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-parity-in-crt-blind-trades.md): odd/even distinction forces additional support markings.
- [Armstrong finite wheels and primitive transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/armstrong-fixed-wheel-full-census-to-primitive-transfer.md): full support count versus a named carry-dependent subfamily.

Shannon's exact parity circuits similarly isolate an additional marked choice inside a rectangle; here the even coordinate has precisely one extra color choice at equality and all other axes remain monochromatic. This is a local combinatorial parity model, not a statement about global shtukas.
