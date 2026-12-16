# Even padding cannot stop the right-lineage Gilbreath flag from growing

Start at the exact terminal row \(0,0,1,0,0\). Work backwards under absolute difference in nonnegative integers; apart from the terminal comparison itself forbid every earlier odd downward difference. A predecessor edge across an output value \(z\) must therefore rise by \(z\) if \(z\) is odd, and may rise or fall by \(z\) if \(z\) is even. Condition on the [right-localized parity lineage](https://github.com/eliottcassidy2000/abstract-structures/blob/921987409f6517cff17350ca64dcbee64da341ea/abstract-concepts/gilbreath-centered-unit-flag-parity-run-obstruction.md), in which the padding is even and the last three parities cycle \(100,111,101,110\). Unlike the [integer-zero-padding theorem](https://github.com/eliottcassidy2000/math/blob/af695f42e4dd7ff9411514151f6f2fcdfd73c95f/research/weil-gilbreath-zero-padded-flag-forced-triangular-growth.md), **the even padding can have arbitrary nonnegative magnitudes, and need not be zero**.

**Theorem.** At reverse depth \(d\), the height is at least \(d\). Thus no uniformly bounded integer lift follows this entire parity lineage, even with unlimited positive even padding. The estimate does not treat the reflected lineage or trajectories which leave the three-bit suffix class.

## Two-column proof

Let \(u_d,v_d\) be the first two values of the final triple, and \(c_d\) the even value just to its left. In a backwards step the three old suffix values become differences between the last four new entries. Since \(u_d\) is always odd, the first two entries of the new suffix satisfy
\[
u_{d+1}=c_{d+1}+u_d,\qquad
v_{d+1}=u_{d+1}\pm v_d.
\]
The sign can be negative only if \(v_d\) is even and \(v_d\le u_{d+1}\). In particular all \(u_d\) are positive odd and nondecreasing; \(v_d\) is even when \(d\) is even and odd otherwise.

At any even depth \(d\), the next step after the choice is forced to add, because \(v_{d+1}\) is odd. Hence
\[
v_{d+2}=u_{d+2}+u_{d+1}\pm v_d>u_{d+2}.
\]
The strict inequality holds in the subtracting branch because the subtracted \(v_d\) is even and cannot equal the odd \(u_{d+1}\). Thus for even \(d\ge2\) one always has \(v_d>u_d\). Starting at \(v_0=0\), \(v_2\ge2\). In a two-step adding branch \(v_{d+2}\ge v_d+2\). In a subtracting branch, \(u_{d+1}\ge v_d+1\) by parity, and monotonicity gives \(u_{d+2}\ge v_d+1\); hence \(v_{d+2}\ge v_d+2\) here too. Induction yields \(v_{2k}\ge2k\). At the intervening odd depth a plus choice yields \(v_{2k+1}\ge2k+1\), and a minus choice requires \(u_{2k+1}\ge v_{2k}+1\ge2k+1\). This proves the height bound.

In particular all flag-free lifts of this right-localized parity crop with cap \(B\) stop by depth \(B\), not just lifts with an exact-zero strip. The preceding parity classification leaves only a reflected candidate if odd runs are capped by three. Reflection changes which sign is forced over an odd drop, so the proof does not automatically apply there. No claim is made about prime windows, the prime-2 wall, or the full Gilbreath conjecture.
