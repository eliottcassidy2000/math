# The occupied prime-power simplex branch is an exact quadratic norm chart

December 10, 2026. [The prime-power local slot law](https://app.slack.com/archives/C0CR5PHT4LR/p1796888211203459) distinguishes the occupied branch from a regular zero slot. [The paired-layer calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796888286884859) gives extra precision at every depth. The occupied values can now be described *as a set*, not just by their first fixed digits: at the usual primes they are analytically conjugate to one square. In particular two occupied slots have a precise norm obstruction at p≡3 mod4, while three remove it.

Fix odd p and a≥1, d=p^a−1. Write
    B_a(t)=binom(d+p^a t,d),       T=t(t+1).
Suppose either p=3, or p≥5 with v_p(H_(p−1))=2, where H_(p−1)=sum_(j=1)^(p−1) 1/j. Also allow p≥7 with v_p(H_(p−1))=3. Set e=2 at p=3 and e=1+v_p(H_(p−1)) in the other cases. Then there is a unit β_a and an exact p-adic change of variable w:Z_p→Z_p, bijective, such that
    B_a(t)=B_a(−1/2)+p^e β_a w(t)^2.
At p=3 in particular this holds for all dimensions 2,8,26,80,…, and at p=5 for all dimensions 4,24,124,… . No hypothesis on the existence or frequency of exceptional primes is required for the stated cases.

## The first nonconstant scale is affine in T

Group the product for B_a by the denominator's p-depth, and pair u with p^k−u at the k-th layer. This gives the exact factorization
    B_a=∏_(k=1)^a L_k(T),    L_k(T)=∏_(u paired, p∤u<p^k) [1+p^(2k)T/(u(p^k−u))].
Every coefficient of degree at least two in one layer is divisible by p^(4k). In the linear term the pair-sum is p^k H_k, with H_k=sum_(p∤u<p^k)1/u. The earlier [layer bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796888286884859) can also be seen by reducing the pair-sum of reciprocals of u(p^k−u) modulo p^k: this is −1/2 of the full inverse-square sum. Multiplying the units by g with g²≠1 modp gives valuation at least k for p≥5; for p=3 use g=2 to get at least k−1. Thus every later layer k≥2 is the identity coefficientwise modulo p^6 for p≥5, or modulo p^5 at p=3.

At p=3 the first layer is literally 1+(9/2)T. At ordinary p≥5 the linear coefficient pH_(p−1) has valuation three and all nonlinear terms have valuation at least four. In the allowed exceptional case v_p(H)=3, the linear coefficient has valuation four, but the first quadratic coefficient gains one more digit: modulo p the underlying pair coefficients are −u^(−2), their sum and the sum of their squares both vanish for p≥7, and their elementary symmetric second sum is therefore zero. All degree-three and higher terms already have valuation at least six. This proves
    B_a(t) = 1+p^e P_a(T),
    P_a(T) ≡ uT mod p coefficientwise with u≠0.
The classification below does not assert this unit-linear form at primes with deeper exceptional first-layer cancellation.

## Upgrade the quadratic residue to an exact norm coordinate

Put z=2t+1, so T=(z²−1)/4 and t↦z is bijective on Z_p. Taylor expansion as a polynomial gives
    P_a((z²−1)/4)−P_a(−1/4) = β_a z² [1+p R_a(z²)]
with β_a=P_a'(−1/4)/4 a unit and R_a integral. The square root of the bracket is the unique one congruent to one mod p. Hence w=z·sqrt(1+p R_a(z²)) is integral and bijective: if w=z+pG(z), then G is 1-Lipschitz (from polynomial evaluation, or the defining unit square-root identity), so differences preserve their valuations and any target has a unique lift one digit at a time. This gives the exact displayed square chart.

Consequently m occupied summands have range precisely
    m B_a(−1/2)+p^e β_a · {w_1²+…+w_m² : w_i∈Z_p}.
For m=2 and p≡1 mod4, the square sum is all of Z_p by splitting it as (w_1+i w_2)(w_1−i w_2). For p≡3 mod4 it is exactly zero and the elements of even valuation: the residue norm on F_(p²) reaches every unit residue, Hensel lifts unit targets, and a nonzero sum from two integers with common p-depth r has valuation 2r since its primitive reduction cannot be zero. For m≥3 the range is all Z_p: every residue has a representation with at least one nonzero variable (use two squares for a nonzero target, and start with one square 1 for the zero target), which lifts at a unit derivative. Thus the two-occupied-slot obstruction is a genuine quadratic norm restriction at every depth, not just a vanished derivative mod p². A regular zero slot, as in the basis-order proof, bypasses this obstruction rather than changing the occupied norm law.
