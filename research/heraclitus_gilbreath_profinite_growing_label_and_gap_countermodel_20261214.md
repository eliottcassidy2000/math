# A single divergent prime tape matches eventual congruences at every modulus

**PROVED**, for increasing prime subsequences that may skip primes. Extend [Shannon's infinite anchored countermodel at one fixed modulus](https://github.com/eliottcassidy2000/math/blob/275d26871d3d27200aefab6ab1228c07d3db4a0d/research/gilbreath_infinite_anchored_countermodel_fixed_lower_chart_20261214.md).

Write q_n for the n-th genuine prime. Prescribe any exact consecutive-prime prefix and any sequence of finite lower bounds on the eventual labels, gaps, and wall heights. Then there is **one** infinite increasing prime tape P_n extending that prefix, with its entire situated triangle identical to the real prime triangle modulo 4, whose exact wall and gaps satisfy the prescribed eventual growth; and for every fixed integer modulus M, both

~~~text
P_n ≡ q_n (mod M);
P_n−P_(n−1) ≡ q_n−q_(n−1) (mod M)
~~~

hold for all sufficiently large n. In fact one can require the gap and label congruences modulo L_n=lcm(8,1,2,…,n) at every index. More generally choose arbitrary finite M_n divisible by 8, provided each q_n is coprime to lcm(M_n,M_(n+1)) on the synthetic tail. Impose each label's residue modulo D_n=lcm(M_n,M_(n+1)); then both endpoints of gap n satisfy the mod-M_n requirement. For L_n this reduction condition holds for n≥3 because q_n>n+1, and on the exact prefix congruence is automatic.

## Why arbitrary preassigned growth needs no uniform AP theorem

Use the reference mod-4 wall orientations and its infinitely many positive comparisons, as in the linked proof. Start the synthetic insertion at the next positive comparison after the required prefix and reduction threshold. At depth n, with previous prime P and already determined interior right-diagonal drivers of sum S, insert a next label Q=P+S+z. Any z>0 even makes all new interior folds positive, leaving final right-neighbor z. Every even interior fold has the same residue under reflection modulo 4. To match the odd wall, choose z greater or less than the previous wall height according to the reference wall direction. This reproduces the wall mod 4 by induction: z has its prescribed even residue since all terms in P+S reduce to the actual interior recurrence modulo 4 and Q belongs to its specified class.

For one positive comparison and the following m negative comparisons, all target moduli D_n in that block are **fixed before** choosing the recharge prime R. An arbitrarily large R in its particular reduced class makes the new wall ≥R/2. Put T=max(1,m), and at each negative comparison seek the next prime label in its own class by choosing z in [R/(16T), R/(8T)]. All searched intervals have length proportional to R and lie in [R,C R] for a constant C depending on the finite block, exactly as in Shannon's bound by the previous largest label. Thus [the fixed-modulus prime number theorem in arithmetic progressions](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) gives a threshold for each of these finitely many classes, uniformly over endpoints in that scale range by subtracting the asymptotics. Pick R above the maximum *before* starting the block. Reduction modulo 8 ensures all new labels are odd and z is even. The total expenditure is ≤R/8, leaving wall height ≥3R/8 throughout the block. Taking R arbitrarily large also ensures all prescribed finite growth demands in that block. Iterate.

The differences P_n−q_n therefore tend to zero in the profinite topology on the integers while the arithmetic heights can diverge arbitrarily fast in the usual ordering. The result is simultaneous in every **fixed observer modulus eventually**, not congruence at every modulus at one fixed coordinate, not preservation of full higher-modulus triangles, and not an upper bound on the location of the synthetic primes. It leaves the immediate-successor condition completely unmodeled.
