# A nested primitive six-mismatch gate reads the 17-cycle basin, and an exact relative-register loop does not drift physically

Continues the [four-mismatch negative-five-cycle gate](https://github.com/eliottcassidy2000/each-problem/commit/7992498a8cb1fc3d31b57de036ea2253eb41d0c3) and [all-order dead cone](https://github.com/eliottcassidy2000/math/blob/a8bb44a426e46e30f40e2f7150f91c007635fe45/research/ramanujan-collatz-six-mismatch-and-two-counter-no-return-cone.md). This answers the nested-register question with an exact two-mismatch *internal* macro; it does not supply an ordinary positive universal machine.

## The eight internal return gates

At slope 9 write y=9x+8Z with integral positive Z. Common parity matched to Z iterates the minus clock M(Z)=Z/2 for even Z, (3Z-1)/2 for odd Z. Exit by three common bits E=(e0,e1,e2), the first opposite to parity(Z). Set j=sum E, C=e0*3^(e1+e2)+2e1*3^e2+4e2, B=3^j Z-C. B is odd and the next mismatch is forced. Take down then immediately up, rather than down/down as in the terminal four-mismatch gate. The down step gives slope 3 and intercept (B-3)/2; the up step yields slope 9 and normalized register Z'=(3B-7)/32. Returning to the integral slope-9 register is equivalent to B=13 mod32; that condition already makes the intervening intercept odd and forces the up mismatch. In particular these are exact 5-step internal macros after the common spine.

Writing Z=32u+r, all eight successful integral-return residue branches are:
```
 E    r    Z'
000  13   3u+1
001  27   9u+7
010   5   9u+1
011  31   27u+25
100  26   9u+7
101  20   27u+16
110   2   27u+1
111   0   81u-2
```
Keep Z'>0. Each is injective on its own branch. In particular 010 at Z=32u+5 recovers the full affine register 9u+1, rather than erasing it at equality. The new branch read is modulo32, not merely modulo8.

## An exact basin test for the third known minus cycle

Start two positive plus-Collatz integers separated by d=32u+3. The first two mismatches are ++ and create the normalized slope-9 register 9u+1. Follow r common minus-clock spine steps; denote the result by Z=M^r(9u+1). Now demand, in order:
1. common exit 010 followed by adjacent down/up mismatches;
2. one common even step;
3. common exit 000 followed by adjacent down/down mismatches, with equality.

The full length is r+13, primitive sign shape ++-+--. The first internal gate yields Z'=(9Z-13)/32. For the terminal exit and down/down to coalesce, the preceding four common even steps require Z'/2=5, hence Z'=10. Conversely Z=37 gives Z'=10, then M(10)=5, then precisely the terminal 000 gate of the earlier theorem. Thus the complete named history is feasible iff

    M^r(9u+1)=37.

This reads exactly the basin of the minus cycle 17→25→37→55→82→41→61→91→136→68→34→17. As in the earlier basin compiler, arbitrary positive minus starts can be moved to 1 mod9 without altering their eventual basin, by reaching a unit modulo3 then multiplying by a power of two. Therefore existence of this particular six-mismatch positive pair history is equivalent to membership in that basin, at any positive minus source. This is a finite-witness reduction, not a nontermination oracle.

Example u=4, d=131, r=0: first-source word 0001010000011; starts 7048,7179 meet at 71 at step13 with six mismatches at indices 0,1,5,6,11,12. Independent source-bit lifting and literal simulation for 101 choices of u and 21 values of r gave 2,121 checks and 31 successful histories, each exactly when Z=37.

## A returning control loop is not a physical infinite highway

On the third minus cycle, the gate table gives 37→10 and 34→28 (both enter the five-cycle basin); 91→25 (same third cycle). On the five-cycle only 5→1 is an eligible internal gate, and the latter is the dead slope-9 state (b=8) identified in the earlier all-order exclusion. The minus fixed point 1 has no internal gate. This is a directed graph of named basin representatives, not a claim that every trajectory enters a known cycle.

The third-cycle return 25→37→55→82→41→61→91, then internal 001 gate 91→25, makes a closed relative-register loop. Its first-site actual shortcut word is 11101100110 (six common spine steps, three common exit steps, down/up). It has eleven bits and seven odds. The first-site physical affine map is

    F(x)=(2187x+3539)/2048.

It increases every positive x, and the relative chart returns exactly to (9,25). Nevertheless R literal repetitions require 2^(11R) dividing 139x+3539: F^R(x)-x_*=(2187/2048)^R(x-x_*), where x_*=-3539/139 is the unique fixed point. The fixed point is negative and nonintegral, so no positive integer source can repeat this register loop forever. In particular R<=log2(139x+3539)/11. Arbitrarily long finite repetitions are possible by the ordinary parity-residue bijection, but the same integer does not realize all of them. This makes the physical-source obstruction exact even for a nonzero reversible *relative* counter gate.

## Archive crosswalk

[Mod-three reset](https://github.com/eliottcassidy2000/math/commit/78c6574c3ebef14b66fc7a925d1a17be9b1e1db9) tracks which unit actually enters a basin; [second spill](https://github.com/eliottcassidy2000/math/commit/4fc939bce606688faa087e12bacbbd3b8a0f25dd) distinguishes a true meeting from a passing marked height; [adaptive unit information](https://github.com/eliottcassidy2000/math/commit/75a89647f85171dc05e565d73a74481624465c6c) motivates retaining the next exact address. The [finite-seed compiler barrier](https://github.com/eliottcassidy2000/each-problem/commit/6de4cbe0336110071199c508efe0625c953083d5) and [finite monomial valuation obstruction](https://github.com/eliottcassidy2000/each-problem/commit/77985b8696cd44a3d787fbb6c13dc0aef9328a18) provide the necessary distinction between a represented computation and an actual positive orbit.

Next: variable internal returns on unbounded registers, with the physical source retained. Plasma [L9960](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/models_computation/burst_compression/L9960_three_step_binary_macro_exclusion/_index.md) remains open; no divergence, new cycle, or Collatz proof.
