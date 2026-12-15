# Choosing the Pascal endpoint spacing after the age saves a power of the block depth

For an age i and fixed positive spacing d, let Q_i(d) be the Hamming charge of a single pair of endpoint impulses after i Pascal steps. Euler's [exact two-endpoint pairing](https://github.com/eliottcassidy2000/each-problem/blob/383fd57e62c72fa2d9761f3c9552bc43cbf95325/gilbreath/pascal-tail-dyadic-endpoint-pairing.md) and [sharp arbitrary-spacing floor](https://app.slack.com/archives/C0CR5PHT4LR/p1797359138561249) give min_d Q_i(d)=2^(w(i)+1−b(i)), where w counts the 1-bits of i and b is its longest consecutive 1-run. The same formula covers i=0 with b=w=0. Euler's [dyadic fixed-spacing calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797359360180849) gives min_d Σ_(0≤i<2^h) Q_i(d)=3^h+1, uniquely at d=1 for h≥1. One can quantify exactly the order lost by committing to the spacing first:

    Σ_(0≤i<2^h) min_(d>0) Q_i(d)  ≍  3^h h^(-log_(3/2) 2).

In particular the best fixed-spacing bank spends a factor comparable to h^(log_(3/2)2) more than the independently optimal bank on the same dyadic age range. No assertion is made that either selection is realized on the actual prime tape.

## Tilt the bit measure, not the endpoint geometry

Under the probability measure on h-bit words that gives word i mass 2^w(i)/3^h, every bit is independent and equals one with probability p=2/3. Let L_h be its longest run of ones. The left side is exactly 2·3^h E[2^(−L_h)]. It remains to establish E[2^(−L_h)]≍h^(−β), β=log_(1/p)2. This uses the tilted bit measure because every word contributes a Hamming bank of size 2^w(i); uniform ages have a different longest-run scale.

For the lower bound let m=ceil(log_(1/p)(2h)). The union bound for a run starting anywhere gives P(L_h≥m)≤h p^m≤1/2. Hence E[2^(−L_h)]≥2^(−m), which is at least a positive constant times h^(−β).

For the upper bound first get a uniform short-run tail without an extra log h loss. The expected waiting time τ_m until the first m consecutive ones is (1−p^m)/((1−p)p^m). To check the formula, let E_j be the expected additional waiting from a run of length j. Solving E_m=0 and E_j=1+pE_(j+1)+(1−p)E_0 gives the expression. Split the word into disjoint blocks of length ℓ=ceil(2/((1−p)p^m)). By Markov, each block contains a full run with probability at least one half. Hence P(L_h<m)≤2 exp(−c h p^m) for a fixed c>0, using independence of whole blocks and ℓ≤C p^(−m). If t=floor(log_(1/p)h), then L_h≥t contributes at most 2^(−t). For j≥1, L_h=t−j contributes at most 2^(−t+j) P(L_h<t−j+1). After the preceding exponential bound the sum of these contributions is bounded by a constant times 2^(−t), because ∑_(j≥1) 2^j exp(−c' p^(−j)) converges. Thus the exponent and its absence of a logarithmic correction at this order are rigorous.

## Finite exact evaluation

If desired the sum can be computed without enumerating all ages. For each m, a DP with states 0,…,m−1 counts weighted words avoiding m consecutive ones: reading 0 returns to state zero with weight one, reading 1 increments the run state with weight two unless it would reach m. The differences of successive cutoff totals are the exact weighted longest-run distribution; multiply mass at run length b by 2^(1−b). The DP is unrelated to the earlier carry decoder for a fixed (i,d): it averages over ages *after* the optimum spacing is selected. The remaining Gilbreath problem is whether any certified replenishment or geometry of genuine endpoint separations can buy comparable savings without freely choosing d.
