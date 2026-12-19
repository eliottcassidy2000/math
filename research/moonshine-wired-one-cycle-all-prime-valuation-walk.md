# Arbitrary relative valuation walks on one cycle, at all primes

This removes the earlier p>L restriction from the [isolated-jump construction](https://github.com/eliottcassidy2000/math/blob/b15dbda9c0c973d4e11cac8283561dd36dfd42b9/research/moonshine-wired-single-cycle-arbitrary-valuation-walk.md). Use the same simple cycle with L+1 legs, guard splits (t,L−t), and on every other leg splits (a+t,b+L−t). Margins are those at t=0. Exactly t=0,…,L are feasible.

Let S be any finite set of primes, including 2 if desired. Prescribe a profile h[p,t], up to an additive constant at each prime. Subtract the known guard profile v_p(binomial(L,t)). For step i let δ be the prescribed difference after this subtraction. At each p choose k with p^k>L, and place the following two congruences for leg i:
- A=a+i+1 has exact valuation k+max(−δ,0);
- B=b+L−i has exact valuation k+max(δ,0).

Choosing a number of exact valuation r can be encoded as one congruence to p^r modulo p^(r+1), so CRT across S supplies independent nonnegative a,b on this leg. At time i this leg's ratio (b+L−t)/(a+t+1) has valuation δ. At every other step t its two arguments are B−(t−i) and A+(t−i). Both have valuation v_p(t−i)<k, so this traffic at lower scales cancels *within the leg*. Each leg therefore realizes one isolated prescribed jump simultaneously at every chosen prime. Multiplication and telescoping finish the proof.

In particular binary valuations on one simple cycle can have arbitrarily long exact plateaux, with an arbitrarily high intervening spike before a strict decrease. This does not contradict the exact fixed-rank digit algorithm or establish hardness in rank one. Articulation charges still just translate the joint profile.

The construction also gives a bit bound: each CRT modulus for each leg has logarithm at most the sum over p of (k+|δ|+1)·log₂p; choosing the least nonnegative residue bounds every edge offset by its modulus. No claim is made about prescribing absolute baseline costs.
