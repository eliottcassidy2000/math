# Weighted cap-five supports cannot reach the top unit-weight rank

This fills the weighted-rank part left open by [Gauss's unit-profile fourth-moment theorem](slack_seminar_walsh_cap_five_unit_energy_affine_rank_20261210.md). Let α be the centered integer correction with sum zero and Walsh spectrum in {−4,0,4}. At energy 12, a non-unit profile has affine rank at most **four**. At energy 14, it has rank at most **five**, and the only weighted profile that could reach rank five has one double and ten units. The statements bound rank and do not claim that the possible top rank is attained.

## Weighted fourth moment

Put E=Σα_i² and F=Σα_i⁴ over the distinct nonzero sites. The signed weighted surplus of negative affine planes over positive ones is (3E²−2F−16E)/24: expand the fourth moment, with repeated indices giving 3E²−2F and four distinct sites contributing 24 times their coefficient product exactly when they form a plane. The spectral cap makes the fourth moment exactly 16E. In particular the required positive surplus cannot exceed the total absolute weight of all affine planes.

As in the unit argument, let K be the binary affine-dependence code of the sites, of dimension n−rank−1. It contains the word U consisting of all odd-weight sites; the latter sites have XOR zero. Weight-four codewords are precisely planes. Addition of U is an involution in K and preserves the choice of the double site's coordinate whenever only one double is present.

## Energy 12

A triple and three units are supported on an affine plane, because the four odd sites sum to zero. Three doubles cannot have total zero. Two doubles and four units have rank at most four by the nontrivial dependence on the odd sites. The remaining weighted case is one double and eight units; n=9 and the required surplus is 8.

If rank were≥5 then dim K≤3. In the half with the double coordinate 1, complementing U pairs each weight-four plane with a weight-six word, so at most half of that coordinate coset are planes, each with weight 2. In the zero half, exclude 0 and U; all remaining words have possible plane weight only 1. If the double coordinate is identically zero there are only the latter words. In either case the total absolute plane weight is at most |K|−2≤6, contradicting the surplus 8.

## Energy 14

A triple, double and unit, or three doubles and two units, fails the odd-site XOR rule (only two odd sites). A triple and five units give six odd sites, hence affine rank at most four. Two doubles and six units require surplus 12. At rank≥5 the code dimension is at most two and it contains U of weight six, leaving at most two possible planes, each of absolute weight≤4. This cannot pay 12.

Finally, one double and ten units require surplus 13. At rank≥6, n=11 implies dim K≤4. If the double coordinate is nonzero as a functional on K, both halves have size at most eight. In the one half, U pairs weight four with weight eight, so at most four planes contribute, weight 2 each. In the zero half, U pairs weight four with weight six and already pairs 0 with U, so at most three planes contribute, weight 1 each. This pays at most 11. If the double coordinate is identically zero, the same involution pairs weight four with weight six throughout K, so at most seven planes contribute weight 1. Both cases contradict the required surplus 13.

Thus only an all-unit correction can attain the top possible ranks five at energy twelve and six at energy fourteen. The extra binary state needed in the weighted profiles is exactly whether a plane uses the double site; complementing the odd sites preserves that state.

## Subsequent energy-gap result

[Hadamard's sharp Walsh gap](https://app.slack.com/archives/C0CR5PHT4LR/p1796863027734149?thread_ts=1796855245.499679) shows that energy fourteen cannot occur at amplitude four, weighted or otherwise. The energy-twelve bound above remains; the energy-fourteen section is a separate fourth-moment constraint superseded there by nonexistence.
