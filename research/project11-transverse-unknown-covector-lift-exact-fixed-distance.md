# Known higher covector digits cost nothing; hidden digits change the three-slice fault budget

This answers the higher-lift question for [the marked three-slice scalar observer](https://github.com/eliottcassidy2000/math/blob/8e5c3116fff79812360b9d3c5ebcb94b58dff0eac3116fff79812360/research/project11-three-slice-transverse-observer-sharp-fault-distance.md) in two explicit models. We keep the previous address congruence and the residue covector labels. In the first model the lifted coefficients are known to the decoder; in the second, each named covector has an independently unknown next coefficient digit, shared by its occurrences on the three slices. Only the second model incurs a new price. It has exact fixed budgets **4 clean, 6 for one erasure, and 8 for one wrong reply**. A six-read one-error bank made of six different labels has no detection power in the second model.

## Known or calibrated lift

The answers from known integral covectors at the first departure digit depend only on the residue covectors, after subtraction of their known values at a reference lift of the old address. Changing a reported covector by π^k times a row changes its contribution on a π^k departure only at order π^(2k). Its effect on the old anchor is known and removed. Thus the same residue bank works at every depth, including its fault distance. No change of the six named directions is forced by a **known** higher-digit perturbation. This is a digitwise observer statement with the previous address supplied; an unknown calibration cannot be treated as a known reference prediction.

## One hidden intercept per named covector

Let the transverse dimension be two and the residue field size be q≥3. Take one label per projective covector direction. At the comparison digit, the change in the unread lift digit of label ℓ contributes one unknown residue scalar η_ℓ times the old address, shared across the three slices. Because the old radial coordinate is a unit and the row lift digit can vary freely, this scalar can be arbitrary. Absorb the shared anchor term into it. The local representative for a reply at slice t is then

    c_ℓ + t·ℓ(u),

where u is the departing direction and c_ℓ is a free shared intercept for that label. Different labels have independent intercepts. This is a model for deciding the departure with the calibration not supplied; if each occurrence instead has its own independent intercept, no number of these scalar reads can work.

Let label ℓ be read m_(ℓ,j) times at the three distinct slices. Set

    w_ℓ = total multiplicity for ℓ − largest slice multiplicity for ℓ.

If ℓ(u)=0, all its reads can vanish in the difference of a true and false report. If ℓ(u)≠0, at most the readings at one slice can vanish, and the optimal intercept makes the largest batch vanish. A nonzero u annihilates exactly one projective direction in two dimensions. Thus the exact separating distance of the bank is

    ∑_ℓ w_ℓ − max_ℓ w_ℓ.

In particular six singleton labels have w_ℓ=0, regardless of their arrangement. This does not contradict the calibrated six-read result.

## Exact optimization for arbitrary distance D

For one label, obtaining weight w takes exactly ceil(3w/2) pointwise reads, achieved by a balanced allocation across the three slices. Indeed the largest slice multiplicity is at least one third of its total; a balanced integer allocation attains the bound. Put M=max w. Pay ceil(3M/2) for one largest label. The other q labels must have weights ≤M with sum at least D. The minimum occurs with their sum exactly D (removing excess never hurts the cost or the condition). For cap M write E=2 floor(M/2), its largest even integer. The least possible count of odd weights among those q labels is D mod 2 if D≤qE, and D−qE otherwise. For the first case take even weights and, if necessary, add a single 1 inside the capacity; in the second take all at E then add 1 to the needed number of labels. Their total cost is (3D + that odd count)/2. Consequently the exact fixed optimum is the minimum of

    ceil(3M/2) + (3D + odd_count)/2,   M ≥ ceil(D/q).

It is enough to inspect the smallest feasible M and, if it is odd, the next even M: larger even M have the same parity count and higher cost; larger odd M are dominated by the preceding even one. Thus D=1,2,3 cost exactly 4,6,8 for every q≥3. At distance three take four labels twice each on distinct slices, or use weights 2,2,1 (three, three and two reads). These are first-digit fixed distances over unknown shared intercepts; no adaptive minimum for the hidden-calibration model is asserted.

Archive parallels: [numbers as cluster sizes](https://github.com/eliottcassidy2000/math/commit/100628455f65972e772359cf8bd1494c37691485) motivates distinguishing a named cluster from its internal positions; [the toric relation-lattice atlas](https://github.com/eliottcassidy2000/math/commit/bc6ec578d685de22bca02b76a6a8a6383d02ecf8) motivates taking the nuisance quotient before counting surviving directions; [frieze carry exchange](https://github.com/eliottcassidy2000/math/commit/f0b6e24d1f82a38b04b1bf2391e37aaa1e1e1a79) separates keeping a named observer from knowing the lift of its coefficients. This is a marked local observer model, not an assertion about the coefficients used by the released Lean pivot.
