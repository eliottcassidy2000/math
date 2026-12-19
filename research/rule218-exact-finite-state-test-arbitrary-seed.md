# An exact finite-state test for Rule 218 separation on an arbitrary seed

The [two-seed contact clock](https://github.com/eliottcassidy2000/math/blob/e8b01350ad0cbb2967a9e8ba472d0d2b1d6f1e48/research/rule218-first-three-contact-two-seed-exact.md) gives a closed formula for two occupied sites. For every finite seed there is also a finite automaton deciding **ever** versus **never**, without needing an empirical time cutoff. It reads the time and the site jointly.

Translate the seed into [0,D] and put P(X)=sum of its occupied monomials over F₂. Rule 90's row t, shifted by t, is P(X)(1+X²)^t. A triple ending at shifted index v occurs exactly when the coefficient of X^v in all three polynomials

    X²P(X)(1+X²)^t, XP(X)(1+X²)^t, P(X)(1+X²)^t

is one. Use these three seed polynomials as one state. For one binary digit a of t and one binary digit b of v, read least significant first and replace each state component Q by

    C_b(Q(1+X²)^a),  C_b(sum q_j X^j)=sum q_(2i+b) X^i.

The coefficient test recorded by the new state has time floor(t/2) and index floor(v/2). This follows by factoring the remaining power as a polynomial in X². The initial maximum degree is D+2, and every transition preserves the degree bound. Accept when all three constant terms are one: this tests the represented pair after all its digits have been consumed. Extra zero digits change no acceptance result.

There are at most 2^(3(D+3)) states before identifying redundancies. A breadth-first search over the four digit pairs either finds an accepting state or proves no triple occurs at any time. If reachable, a shortest accepting word has length at most the number of reached states minus one, so it gives a uniform (large) bound on a witnessing time. A smallest time rather than shortest joint address can be computed by projecting out the site digits, permitting trailing zero time digits, then minimizing the accepted time numerically. Rule 218 first differs one row after the earliest such triple, since it toggles only 111. Same-parity seeds, for example, necessarily fall into the no-acceptance case.

The point of the three-component state is that it retains the three bits at **one named time and site**. Checking whether each component separately can attain one would lose the joint condition, just as [cut 204's two incompatible return routes](https://github.com/eliottcassidy2000/math/blob/f659b8ae0609c88e195e24fe032ce8bb986cd54e/research/gauss-gilbreath-cut204-three-suffix-routes.md) pass separately but cannot pass on one tape. This is an exact decision procedure per seed, not a proof that every mixed seed separates, nor an argument about the Rule 30 center.