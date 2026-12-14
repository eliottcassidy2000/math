# An identical final real function hides the last SAT comparison

**PROVED for the synthetic midpoint switches.** Combine the [cap-eight compiler](GILBREATH-SAT-SWITCHES.md) with the incoming [real excess-fiber calculation](../../../research/gilbreath_critical_escape_excess_fiber_profile_20261214.md). For an assignment of tied bits, use the resulting positive integer drivers $d_j$ in $F_0(x)=x$, $F_j(x)=|F_{j-1}(x)-d_j|$ on $x\ge0$. Let $S_j=\sum_{i\le j}d_i$. Start the comparison register at zero. For a noninteger $y>0$ let $E_j(y)=\# F_j^{-1}(y)-1$.

There is a solution-count-preserving compilation of 3-SAT with the following properties, simultaneously over all bit assignments of a given instance.

1. All drivers are at most eight. The complete Rule 90 board of the drivers is fixed, as is their entire integer difference triangle from depth one on. The driver multiset and ordered span locks are fixed. All labels pass the wheel modulo three.
2. At the penultimate time the excess occupies exactly the two unit bands $(0,1),(1,2)$, and $E(3/2)$ is odd exactly on satisfying assignments. This is the smallest possible integral excess radius at which this parity can recognize different assignments.
3. The last driver is one. At $x=0$ the register strictly beats it exactly on satisfying assignments. After this comparison the **entire real map** is the same for every assignment. With $S$ the common total it is the linear interpolant of $j\mapsto(S-j)\bmod2$ on integers $0\le j\le S$, followed by $x\mapsto x-S$.

Thus existence of a winning final comparison is NP-complete, and counting settings giving this comparison is #P-complete. The same holds for odd penultimate excess at $3/2$. All amplitudes are bounded. These statements concern the tied-switch model, not the complexity of evaluating a fixed input or of any actual prime array. The [Big O Speedrun 3-SAT page](https://bigospeedrun.com/3sat) prompted comparing compressed observations with the remaining Boolean choices. No algorithmic running time from that site enters the proof.

## The final six drivers

Use the cap-eight construction **with** guards on literal copies and all cyclic consistency implications. Prepend a single fixed driver 1, changing the initial odd label from 7 to 5. This takes the label to 7 and the register to 1, as required by the compiler. The reference switch moves the two interior drivers by opposite even edits, so the initial driver parities, first differences across and within switches, and total are fixed. On finishing the compiler the label has residue 1 modulo three and the register is 1 on a satisfying consistent copy assignment and 3 otherwise. Satisfying original assignments have exactly one such consistent extension. As usual take every named variable to occur in the formula.

Append the following root stays. Track $R$, the upper end of the positive support of $E$ on noninteger levels. It starts at zero and updates by $R\leftarrow\max(d,R-d)$ by the cited fiber law. Hence before these stays it is at most eight.

| After driver | Label mod 3 | Success | Failure | Radius |
|---|---:|---:|---:|---:|
|3|1|2|0|3 to 5|
|3|1|1|3|3|
|5|2|4|2|5|
|4|1|0|2|4|
|2|2|2|0|2|
|1|1|1|1|1|

Every crossing at a positive noninteger level is transversal. Since the real ray eventually lies above the level, the excess is odd iff the initial value $F_j(0)$ exceeds the level. This proves the parity test and membership in the indicated complexity classes by evaluating the integer register on a guessed setting. Below radius two, $E(3/2)$ is always zero. In fact with radius one the entire excess is already fixed by total mass.

To see the complete loss of information in the last fold, for $x\ge S$ every subtraction goes forward and the result is $x-S$. Any noninteger $y>1$ already has its sole preimage there by radius one. Continuity implies that $[0,S]$ maps into $[0,1]$. All breakpoints are integral by induction, and at integers the parity is fixed by $S$. This proves the explicit interpolant. The comparison uses the orientation **before** taking the final absolute value. Even storing all output levels afterwards cannot recover it.

**FINITE-EXACT.** Run `python3 -B gilbreath_sat_fibers.py` here. The [checker](gilbreath_sat_fibers.py) tests all 4,096 copy assignments for two ordered clauses using every sign pattern on the same three variables. It compares the unit-band excess recurrence, final comparison, driver observations and original solution counts, and checks the complete integer breakpoint list in 128 cases.
