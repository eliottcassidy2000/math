# Sharp language entropy in the supercritical 10/110 physical peak model

25 December 2026. The [upper first-hit bound log_3(K/3)](https://github.com/eliottcassidy2000/math/commit/8d0a33a37d9f4db3b9eff3c8e2dc05dcfb9eaf3a) counts an overlap-strip language. The corresponding symbolic entropy is actually attained by ordinary-integer first-hit *families* (different seeds); this does not prove that the upper first-hit exponent as a function of seed size is attained.

Fix 3<K<27/8. Use homogeneous macro ratios E=9/8 for 110 and C=3/4 for 10; set α=ln E, β=−ln C, L=α+β=ln(3/2), Δ=ln(K/3) in (0,α). At macro boundaries s=ln(y/x) lies in [0,L+Δ]. The physical peak of E is its second odd step, with multiplier 9/4 on the entrance; its exit must stay ≥x and peak ≤Kx. In homogeneous log coordinates this means E is allowed exactly for 0≤s≤β+Δ. The C move's no-drop requirement is s≥β, and its earlier peak is automatically <K since the entrance is at most K/2. Thus C is allowed exactly for β≤s≤L+Δ.  

## The actual free-choice commutation cell

At s∈(β,β+Δ), both macro choices are legal. Put r=s−β∈(0,Δ).
    C takes s to r, then E is forced, reaching r+α;
    E takes s to r+L, then C is forced, reaching r+α.
The two possible two-macro words CE and EC lead to the **same homogeneous boundary state**, with the same total physical time 5 and odd count 3. They preserve strict ascent on both intermediate words. The choices take the same common phase to its next two steps, and the next state r+α is outside the choice interval since 2α<β (equivalently 81/64<4/3). In particular choice cells do not overlap their forced second macro. Outside (β,β+Δ), the macro continuation is unique (ignoring equality boundaries which may be handled by the strict version).

The common phase modulo L is the irrational rotation by α. A phase lies in (β,β+Δ) iff its actual lift is in that interval: the only doubled lift region is [0,Δ], disjoint from it. Thus visiting the choice interval is independent of earlier lift choices. Starting at s=0 (root) the number of these visits in J macros is (Δ/L+o(1))J by equidistribution. Ignore the at most finitely many boundary equalities and one possible unfinished choice cell at the last step. Consequently there are at least
    2^((Δ/L−o(1))J)
different legal homogeneous macro words of J+O(1) steps, all with the same total numbers of E and C when terminated on a common state outside the two-lift region. The matching upper rate was proved in the preceding note even for perturbed actual affine trajectories in the fixed physical band. In terms of physical length, their rate is exactly Δ/(2L+β)=log_3(K/3).

## Make these physical first drops rather than abstract phase paths

Use a common terminal phase in a closed subinterval of (Δ,β) with nonempty interior. The rotation returns within bounded extra time uniformly in the initial phase by minimality; the actual homogeneous lift there is uniquely low. The C macro would descend below the root because s<β. Append this terminal C instead of the usual E. For the pre-drop prefix, the normalized heights are strictly above one (after nonempty prefixes) and strictly below K. Equality at one after a positive number of macro steps is impossible by 2,3 prime independence; equality at K can be avoided by excluding the exceptional single visit to the corresponding phase boundary and choosing its interior-safe continuation, costing at most a constant number of binary choices. The odd step of the terminal C also obeys the peak bound.

Every finite parity word determines one residue class modulo 2^T. Choose a sufficiently large positive root in that class. The affine state at each prefix is its homogeneous slope times the root plus a fixed intercept, so all strict peak and ascent inequalities survive and the last step genuinely drops. Uniformly over a finite collection of words we can choose roots large enough for every word separately. Distinct macro words are distinct parity words because 10 and 110 form a prefix-free code. Thus exponentially many distinct physical first-hit word types exist, each with its own infinite positive root progression, rate log_3(K/3) per physical bit.

The two choices commute **only homogeneously**: C after E is (27y+23)/32 and E after C is (27y+29)/32. Their affine intercept difference is six over 32. They are not two options for the same literal positive root. Each word has its own parity residue, and its own large-seed progression. This is exactly the distinction in the [marked affine projector](https://github.com/eliottcassidy2000/math/commit/0b7b4dda5f6fb25cc000a18184ad22dde16ed81f): equal slope does not erase a literal arithmetic offset.

Therefore the macro overlap entropy coefficient is sharp as a word-language rate on realized finite first-hit families, while obtaining first-drop times of order x^log_3(K/3) on individual roots remains open. This is not an unrestricted Collatz convergence argument.
