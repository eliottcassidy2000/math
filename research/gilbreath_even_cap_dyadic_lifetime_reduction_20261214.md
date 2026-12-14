# An even cap drops one extra unit at the dyadic seam

Let L(M,P) be the longest time to zero of a nonnegative integer tape on a cyclic dyadic register P≥4 with entries at most M. The [sharp caps four and five result](https://github.com/eliottcassidy2000/math/blob/8d1c29b974925d50b7f35bba2750fbd2503699db/research/gilbreath_caps_four_five_sharp_dyadic_lifetime_20261214.md) extends to **cap six, still 2P−1**. The general reason is the even-cap inequality

    L(2m,P) ≤ max{ L(m,P), P−1+L(m−1,P) }.

For m=1 interpret L(0,P)=0. This inequality sharpens the mechanical reduction at row P, which views every tape as even at that row but loses one extra unit from the halved cap.

The only tool is the [top-color exclusion](https://github.com/eliottcassidy2000/math/blob/e9ebbe64cc6e27f7b91f08e998b179d37936bcac/research/gilbreath_arbitrary_cap_maximum_runs_truncated_mergers_20261214.md) together with two parity rows of the Pascal stencil.

* If the total input parity is odd, row P−1 is all odd. Its values have form 1+2b with 0≤b≤m−1, simply because the original cap is even. Every subsequent difference is twice the corresponding difference on b. The lifetime is at most P−1+L(m−1,P), with a constant row taking at most one step if b is already zero.
* If the total input parity is even, row P−2 has common parity because the two alternating class sums agree. If there are at least two intermediate input sites (strictly between 0 and 2m), every ancestor interval of length P−1 sees one, so row P−2 cannot attain 2m. It has form c+2b with c in {0,1} and 0≤b≤m−1. Its lifetime is at most P−2+L(m−1,P), again allowing one step if b=0 and c=1.
* If there are fewer than two intermediate sites and the total parity is even, every input is even. The extremes 0 and 2m are even and a sole intermediate cannot be odd by that parity. Divide by two at the start and use L(m,P).

For m≥2, L(m−1,P)≥P from a single pulse, so the constant-row convention does not affect the bound. For m=1 the displayed inequality as written needs the extra constant-row step: the odd branch can be a row of ones at P−1 and dies at P, but L(m,P)=P already covers it. Thus the inequality holds in all cases. In particular m=3 gives maximum at most max(2P−2,P−1+P)=2P−1, using [the cap-three lifetime](https://github.com/eliottcassidy2000/math/blob/e1c8ad374a21efdf41c817b45c7050cb27050941/research/gilbreath_cap_three_gated_second_color_and_sharp_dyadic_lifetime_20261214.md) and L(2,P)=P. The earlier front (4,2,1,0,…) gives equality at cap six.

For an odd cap 2m+1, the same parity-only read yields two branch bounds, for m≥1. At even total parity use row P−2 with common parity and half-cap m; at odd total parity either everything is scaled binary or a full circular cone removes 2m+1 at row P−1, leaving half-cap m−1. Thus this latter branch has bound P−1+L(m−1,P), or P if m=1. The universal bound is max(P, P−2+L(m,P), P−1+L(m−1,P)). For cap seven the even branch gives 3P−4. These are finite cyclic lifetime bounds, not a prime-gap frontier theorem.
