# The dyadic twin sandwich and its one carry at 3³

## 1. What the first three sandwiches determine

The [older dyed gate](../dyadic_twin_gate_catalan_moore_20261205/README.md) and [wheel/tiling calculation](../simplex_tournament_mod18_20261205/TWIN-WHEEL-CONDUCTOR-TILING-PRODUCT.md) distinguish the three boundary cases:
    center 2 : (1,3), unit boundary;
    center 4 : (3,5), the exceptional twin pair;
    center 8 : (7,9), first composite odd power on the obstructed flank.
For every even center m other than a multiple of six, exactly one flank is divisible by three. It can be prime only if it equals three, and (3,5) is the sole positive twin pair obtained in that way. The three even residues mod six, 0,2,4, therefore read as keep both / block the upper / block the lower, respectively, except for the equality with three. Doubling runs between 2 and 4 and never reaches the live class 0. The original 2,4,8 are not canonical seed values of a prime-generating map: they expose the unit, the prime exception, and the first true prime-power obstruction.

The live centers modulo 54 are the nine residues 6n, n mod 9. The factor two comes from evenness and the first ternary digit is fixed at zero, leaving two freely varying ternary digits at 3³. This is also an exact *stopping* statement for the sieve at 3: if 3 divides m, then both flanks are units modulo every power of 3. Thus there is no second or third pruning for primes from this local prime alone. Modulo 27 enriches the transport of addresses and measures how badly the rejected flank fails; it does not certify any survivor as a prime.

## 2. The rejected dyadic flank is an address in the live rail

For a dyadic exponent k≥1 put a=(-2)^k. The blocked flank is 2^k−(-1)^k, with valuation v_3(a−1)=1+v_3(k), by the elementary lifting of 1−3. On the 18 exponent classes mod 18 the blocked flank has valuation one in 12, two in four, and at least three in two, equally split between the signs at each precision. Examples of the first exponent on each positive side with depth at least three: k=9 gives 513=27·19 on the upper side, k=18 gives 262143=27·9709 on the lower side. Neither represents a new prime-power exception.

Use the [previous twin cross-ratio coordinate](../micro_macro_descent_atlas_20261205/TWIN-RAIL-PROJECTIVE-THREE-CARRY.md)
    t=(m−1)/(m+1),        m=(1+t)/(1−t).
Modulo 3^b it bijects centers m≡0 mod 3 with ratios t≡−1 mod 3; for every center residue there is one even lift mod 2·3^b. Take t=−a=−(-2)^k. Then the resulting center address has precisely the depth of the rejected flank:
    v_3(m)=v_3(1−a)=1+v_3(k).
The denominator 1+a is a unit. Moreover multiplication t→−2t generates all ratios t≡−1 at any finite precision, since (-2) has order 3^(b−1) mod 3^b by the same valuation formula. Thus a single dyadic exponent clock reaches *every live residue address* even though the actual dyadic centers reach none. On the center coordinate the move is the rational function (3−m)/(3m−1), not ordinary doubling; it need not send a positive integer to another positive integer or preserve primality. This is an exact change of address, not a twin-prime recursion.

## 3. Why 27 is the first place the two clocks separate

Modulo 27 write the nine ratios as t=−1+3w; w mod 9 has a middle digit w mod 3 and a high digit. Let
    P(t)=1−1/t,            (the inverse of the earlier projective rotation)
    Q(t)=t+9,              (advance the high digit)
    S(t)=−2t.              (native signed-doubling clock)
P and S both advance the middle digit by one modulo 3. But P³=1 on the nose, Q has order three, and P and Q commute mod 27 since P'(t)≡1 mod 3. Their actions together are regular C3×C3: P controls the middle digit, Q the high digit. Meanwhile S³(t)=−8t=t+9 on the nine ratios, so S is a regular C9 cycle. The difference is exact:
    S(t)−P(t)=−(2t−1)(t+1)/t
             ≡ 9 w(2w−1) mod 27
             = 9 [w≡1 mod 3] mod 27.
Thus S=P followed by a high-digit increment only at the middle digit 1. The position of this carry depends on the coordinate gauge, but its total over the three-step turn is one. One can relabel the high digit separately over each middle digit so the carry occurs on the usual last-to-first transition; this does not change the distinction C9 versus C3×C3. Mod 9 there is only the middle digit and the two clocks agree. Mod 27 is the first modulus in this tower where they differ.

In the field-with-one-element sense used in the repo, first keep only the pointed fibers of digit addresses: one selected low address and two layers of three children. That describes the same nine leaves for either move system. Keeping just the leaves, or the 3-cycle seen one level down, cannot tell whether the three-step return is the identity or a carry. This is the same information-design issue as in the [level-11 finite lifting comparison](../nemenyi_frobenius_inverse_fibers_20261206/README.md), not a literal identification with an elliptic torsion group. For the tournament metagraph the reusable test is whether a three-step return fixes the whole continuation state, not merely the count or its first residue.

Replay: node replay.js checks all nine residue states, both regular actions, the single carry, the center change of coordinates, and the 18-class valuation histogram. None of the finite addresses implies infinitude of twin primes.
