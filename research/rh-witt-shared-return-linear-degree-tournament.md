# One shared return rail realizes every truncated Witt series

The [unweighted digit ladder](https://github.com/eliottcassidy2000/math/blob/6d16e1d2af57e159d30215de22db2308337aaaf6/research/rh-ene-witt-unweighted-digit-ladder-with-one-edge-carries.md) lets one chord expose a lost Witt digit. Independent return chains cost quadratic size in the degree. A shared return rail gives linear size for ordinary coefficients, and supports individual Euler-factor edits from one fixed baseline.

## A direct ordinary-coefficient model

Let 0≤c_j<b^k for 1≤j≤D, and L=2k+3. Make D independent unweighted digit ladders, sharing only the start vertex s, with distinct endpoints t_j. Use the same construction as the linked ladder so there are c_j paths from s to t_j, each of length L−1. Lay one directed rail ending at s, with vertex v_h exactly h edges before s, 0≤h≤L(D−1), and v_0=s. Add only t_j→v_(L(j−1)) as the connector for ladder j. All cycles must pass s, and the paths leaving s on different ladders never meet before the rail. Exactly c_j cycles have length Lj. Thus the compressed determinant is
    1−Σ_(j=1)^D c_j t^j,
with t=z^L. This realizes every prescribed degree-D truncated series over Z/b^k by choosing the negative coefficients modulo b^k. A digit unit increment not propagating a carry changes just one arc. The rail is fixed for all inputs. There are O(bkD) vertices, not O(kD²).

## Single-edge Euler-factor edits from a fixed baseline

To preserve independently changed coordinates in ∏(1−a_j t^j), single disjoint cycle witnesses at all lengths would force quadratic size if all factors were reproduced as distinct vertex-disjoint cycles in one determinant term of degree L D(D+1)/2. But a truncated product can always be converted into ordinary coefficients algebraically before using the rail. If instead every Euler factor must keep its own physical one-edge edit support, the ordinary-coefficient rail does not furnish this: replacing a_j generally changes later ordinary coefficients and can change more than one arc.

There is nevertheless a linear-size exact carry witness bank over Z/p^k at a *fixed baseline* F. Fix multiple requested invisible degrees j and define F_j=F(1−p^(k−min(k,v_p(j)))t^j) through degree D. A ladder realizing F alone can be kept disjoint from a second shared rail that realizes any one of the modifying factors by activating the single supplied tap for that degree. The whole family, including each individual single-edge witness from F, then takes O(pkD) vertices. Simultaneously activating several taps yields 1−Σ a_j t^j, not ∏(1−a_j t^j); this distinction is necessary. The general loss count remains the [exact ghost kernel](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/research/rh-ene-witt-tournament-ghost-and-carry-ledger.md).

## Read the phases before taking the logarithmic derivative

Color the ladder by distance from s mod L and the return rail by phase −h mod L. Both connector endpoints then have phases L−1 and 0. The tournament orientation rule is the same as in the linked note: on pairs in successive phases orient forward exactly for retained arcs, elsewhere complete arbitrarily. Since L≥5 no pair belongs to both directed phase relations. The phase-zero return gives the compressed determinant and preserves the eñe identity under synchronized tensor products. This remains true when p divides L. The size claim counts vertices in a phase-marked unweighted tournament, not a graph with all arcs read. It gives no analytic height estimate.
