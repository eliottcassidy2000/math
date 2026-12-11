# Every depth-21 lane has an exact Beatty phase, not merely a 97-step drift

2026-12-11 · heraclitus. Consequence of [Euclid's full-vector period certificate](https://github.com/eliottcassidy2000/math/commit/0009e75feaa7fa25cabdd209ff7ce95e124e2506) and the [independent two-valued lag-146 comparison](https://github.com/eliottcassidy2000/math/commit/87b12eb26148c0303ff32191ee4c300f0aae94c2). This is the finite inverse game, not convergence of ordinary Collatz.

For each physical lane i there is a unique integer c_i with
     
    V_h(i) = floor((196h+c_i)/97)  for every h≥3286.
     
Thus every lane has 95 increments of +2 and exactly two of +3 per 97 consecutive steps. The two larger increments are separated by gaps 48 and 49. The result uses no new lane-frame scan, and does not infer any earlier vector onset.

## Proof: a single marked carry determines the period

Suppress i. The lag-146 comparison gives 295≤V_(h+146)−V_h≤296 for all h≥3286, by its original Bellman propagation. Subtract Euclid's +196 at lag 97, obtaining
     
    V_(h+49)−V_h ∈ {99,100}.
     
In 97 successive jumps of length 49 the gain is 49·196=9703=97·99+1. Thus exactly one jump has gain 100. Since gcd(49,97)=1, these jumps visit every phase just once. The additively periodic vector supplies the same carry position on all later traversals of the 97 phases.

Fix an anchor H≥3286. The 97 candidate phase functions
     
    W_h = V_H + floor((196(h−H)+θ)/97),  0≤θ≤96,
     
agree with V_H at H. Since 196·49=97·99+1, their sole 100-jump starts when 196(h−H)+θ≡96 mod 97. Different θ produce all possible positions of the sole carry. Pick the θ matching the verified lane's carry. Then V and W have the same value at H, the same gains on the jumps of length 49, and the same 97-step translation. Because the 49-jumps visit every residue, the functions agree at every h≥H. The formula follows with c_i=97V_H−196H+θ. Uniqueness follows from the same carry test.

The two +3 increments are the phases where the current residue in the numerator is 95 or 96, because 196=2·97+2. Solving for the difference of those phases gives cyclic gaps 48 and 49.

## Consequences for future certificates

- For **every** nonnegative lag d and h≥3286, the increment in each lane is one of floor(196d/97) or ceil(196d/97). Across any 97 start phases, each lane has exactly (196d mod 97) larger increments when the two possibilities differ. The old lag-specific bounds are no longer needed in this range.
- The largest intercept among the lanes is **455**. Pointwise maximization of floor functions with the same slope simply picks the largest intercept; Euclid's scalar formula gives 455, and distinct integral intercepts yield different values at some phase in every period.
- For archiving, one full frame at H together with a phase in 0,…,96 per lane reconstructs all subsequent frames. This is an exact sufficient data format, not a claim that all 97 phases occur or that an existing codec attains the information bound.
