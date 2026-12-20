# How many named panels remove deterministic Ferrers budget holes?

Use the [deterministic gap-only budget model](https://github.com/eliottcassidy2000/math/blob/4a36c12009a3389eef6b289fb360fe3686481c7c/research/gilbreath-ferrers-deterministic-budget-cantor-and-golden-hole.md). Now repeat it on m identically distributed named panels. The policy may depend on the panel label and its own observed gap but has no coin or cross-panel observations. Budget and error are averaged across panels; independence is unnecessary for these expectations.

Away from golden density write r=ρ(1−ρ)². The exact minimum number of panels that recover the entire randomized frontier deterministically is

    m_min = ceil(1/r) − 1.

On a strict marginal class the optimality condition is still to buy all better classes, none worse, and spend the exact remaining budget. Each geometrically weighted atom can now be bought on any integer number of panels from 0 through m. Thus normalized attainable spends on that class are

    (1−r)/m · ∑_(i≥0) c_i r^i,  with c_i in {0,...,m}.

The m+1 first-digit copies of the full enclosing interval touch or overlap exactly when r≥1/(m+1). If they overlap, every point in the enclosing interval can be peeled by choosing a first digit whose image contains it, and iterating to a vanishing residual. If r<1/(m+1), the first-level copies are disjoint and leave literal holes; repeating the construction shrinks them by r. Thus no smaller panel count can realize all budgets, and the criterion works simultaneously on every class because their geometric ratio is the same.

At the golden density exactly **two** panels suffice. All ambiguous atoms are worth half their cost and classes need not be kept separate. As in the single-panel proof, the atoms below the largest w already spend any amount in [0,T], where T=W−w and W is the ambiguous mass. Two copies of the tail therefore spend [0,2T]. The two largest atoms give translates by 0,w,2w; these intervals overlap because 2T≥w (indeed w/W=5−2√5<2/3). Normalizing by two gives the whole interval [0,W]. One panel fails because T<w. In contrast the nearby nongolden densities require seven panels: at the golden point r=( (3−√5)/2 )² lies strictly between 1/8 and 1/7, and the same inequalities hold in a neighborhood. Thus the exact panel threshold jumps from seven to two at the point where every ambiguous atom has the same marginal value.

This is deterministic time-sharing by a known panel label. It is not a claim about more information in an individual gap or actual primes.
