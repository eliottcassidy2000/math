# Random adjacent driver choices have a quadratic midpoint clock

The [selectable adjacent-driver result](https://github.com/eliottcassidy2000/math/commit/7ec2a727e7d09d5a7e1225b5d7867c872f7b1d03) can merge one stubborn midpoint in a linear number of folds. The [prescribed alternating word](https://github.com/eliottcassidy2000/abstract-structures/commit/b7db29dfaa00f51bc18e8ba5a9f52a173b498c48) has its own linear clock. In a different toy model, choose independent drivers from {C−1,C}, with probabilities p,1−p. The worst midpoint has exact expected merger time C(C−1) when p=1/2. We also get exact biased means and the fair exponential rate. This randomness is an assumption about the drivers, not a model claimed valid for primes.

## Billiard path for the midpoint

The two heights c−1,c+1 remain two apart until their midpoint hits a driver and becomes zero; until then the midpoint follows the same absolute-difference folds. Put N=C−1. For starting midpoints 1,…,N the two reflections stay in 0,…,N until absorption at 0. Order the live midpoints along the alternating path beginning at zero:

    0, N, 1, N−1, 2, N−2, … .

Successive transitions across this path use driver N and driver N+1 alternately, beginning with N. At the far endpoint the unused letter fixes the midpoint. Stop permanently at zero. Thus position j (not the original integer midpoint value) performs a reversible nearest-neighbor walk on 0,…,N, absorbing at 0 and holding at N on the unused letter. Its ordered edge weights w_j, on j−1↔j, alternate p,1−p starting with p. In particular the shortest selectable merger from position j uses j folds; random letters spend time undoing earlier motion.

## Exact expectation and rate

Let H_j denote the expected absorption time from position j. The first-step equation is

    w_j(H_j−H_(j−1)) − w_(j+1)(H_(j+1)−H_j) = 1,

with H₀=0 and w_(N+1)=0. Summing backwards gives

    H_j = Σ_(i=1)^j (N+1−i)/w_i.

For fair letters H_j=j(2N+1−j), and H_N=N(N+1)=C(C−1). If one fixed bias must minimize the worst mean, write U=Σ_{i odd}(N+1−i), V=Σ_{i even}(N+1−i). The optimum is (√U+√V)², at p=√U/(√U+√V) (for N=1 use the deterministic absorbing letter). Hence choosing the best stationary bias still has quadratic worst mean. For C=10 the worst midpoint can be steered in 9 folds, but fair random drivers take 90 on average.

For fair letters the killed transition matrix on the live path has eigenvectors sin(jθ) with θ=(2s−1)π/(2N+1), s=1,…,N: the boundary equations are u₀=0 and u_(N+1)=u_N. The Perron root is cos(π/(2N+1)). Consequently from any live midpoint the probability of no merger through t folds is asymptotic to a positive start-dependent constant times cos(π/(2N+1))^t, for fixed C and t→∞. The same exponential rate holds for failure to simultaneously synchronize all adjacent same-parity inputs in 0,…,C: it is the union of finitely many midpoint survival events, with lower bound from any one midpoint. No independence between these events is needed. This is a rate statement in t, not a uniform-in-C bound on the expected time of the maximum.
