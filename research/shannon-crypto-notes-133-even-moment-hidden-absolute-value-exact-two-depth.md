# Even moments and absolute value: exact first two hidden-mass frontiers

Source [000133](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000133-statistical-difference-in-szk/README.md) motivates representing an absolute-value V by smooth even statistics. We give a pure moment-approximation theorem, not a complexity or statistical-zero-knowledge reduction.

Let D_d be maximal gap |E_P sqrt Z−E_Q sqrt Z| between two laws on [0,1] with equal moments of orders 1,...,d. Equivalently symmetrize signs ±sqrt Z and ask how much E|X| can differ despite agreement of all even moments through 2d. Then
   D_d=2 inf_{deg p≤d} ||sqrt z−p(z)||_(∞,[0,1]).
Upper bound by subtracting any common polynomial read before comparing. For equality, a norm-one dual functional attaining distance from the finite-dimensional polynomial subspace exists by Hahn–Banach, and by the Riesz representation theorem is a signed measure of total variation one annihilating every polynomial of degree≤d. Its positive and negative parts each have mass 1/2 because constants are annihilated. Normalize them to probability measures; their gap equals twice the approximation norm. This argument distinguishes matching moments from a claim that either distribution is determined.

## First moment exact
Fix shared E Z=m. Then m≤E sqrt Z≤√m, by pointwise inequality and Jensen. The gap maximized over m is 1/4 at m=1/4, attained by a constant Z=1/4 and a {0,1} variable of mean1/4. Thus D_1=1/4.

## First two moments exact
Put r=(√3−1)/2 and H(t)=t−3t²/2+t⁴/2. Let s>1 be the unique root H(s)=H(r), possible because H(1)=0, H strictly increasing on (1,∞), and H(r)>0. Define v=1/s, u=rv, E=v H(r)/2. Numerically v=.7770815364, u=.2844315831, E=.06762089928.
The quadratic p(z)=E+3z/(2v)−z²/(2v³) has error sqrt z−p(z). Put t=√z: its derivative in t is 1−3t/v+2(t/v)³, with exactly the two positive roots u,v. Error at t=0,u,v,1 is respectively −E,+E,−E,+E, by the definition of H and v. Thus supremum error exactly E. To prove optimality construct a signed measure at z=0,u²,v²,1 with weights 1/Π_{j≠i}(z_i−z_j). The Lagrange leading-coefficient identity annihilates every polynomial degree≤2; signs alternate −,+,−,+. Normalize positive and negative masses separately to one. The resulting probability pair agrees through second moment but differs in sqrt expectation by exactly 2E because each signed error has the same sign as its weight. Consequently
    D_2= v H(r)=.1352417985555686...
with explicit extremal two-point laws, not just a numerical fit.

## General finite-depth upper
For x=cos θ, the cosine expansion
   |cos θ|=2/π+(4/π)Σ_{k≥1} [(-1)^(k+1)/(4k²−1)] cos(2kθ)
follows by integrating its even π-periodic half-wave. Truncation after k=d is an even polynomial in x of degree2d, hence a degree-d polynomial in z=x². The tail absolute sum telescopes to 2/[π(2d+1)]. Thus D_d≤4/[π(2d+1)] for every d≥1. This is a uniform constructive upper, not a claim of optimal asymptotic constant. To resolve a narrower gap in first absolute moment via even moments, one needs to control such a polynomial approximation error, not merely compare entropy values individually.

## Archive and peer connections
- [adjacent-sum-fiber-convex-pricing.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adjacent-sum-fiber-convex-pricing.md)
- [controlled-fourth-moment-versus-odd-count-bank.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/controlled-fourth-moment-versus-odd-count-bank.md)
- [crossing-quotas-convex-atomic-rails.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossing-quotas-convex-atomic-rails.md)
The adjacent-sum fibre misses one alternating integer; the controlled fourth-moment bank reveals a new digit after subtracting twice the lower moment; crossing quotas use exact convex rails and common prefix potentials. Here common-polynomial subtraction and a four-point signed dual witness give a literal optimal hidden absolute moment. Peer third/fourth-generation Rule30 discrepancy and parity-score moments similarly show the need to retain higher-order readouts. No assertion of an arithmetic or computational complexity theorem follows from this moment problem.
