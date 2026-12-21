# One 19-bit word detects the entire Gauss smaller-rival family

Read-only input: [Principia's inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction). Local input: [Gauss's all-depth strict barrier with a smaller inverse predecessor](https://github.com/eliottcassidy2000/math/blob/cf2c109f011b840a8ae8b59a77292ccdd35cf436/research/gauss-principia-collatz-smaller-predecessor-before-first-drop.md). No Principia contribution was made.

Gauss's original valuation cylinders use (1^(r−3),2,6,1) for r≥12. To detect whether any of these words occurs anywhere on an odd trajectory, it is enough to detect the depth-12 word (1^9,2,6,1): any longer word contains it as a suffix of valuation letters. In shortcut time encode a valuation a by the initial odd bit 1 and its a−1 following zero bits, and append the next odd bit to certify the last valuation exactly. The detector word is
```
w = 1111111111010000011
```
of length 19. The proper borders are exactly the last/first one and two bits. If a proper border of length 3–10 existed, the suffix would end in at least three ones. Any longer border would contain another occurrence of the opening ten-one run, which only starts at position zero.

## Exact law over seed classes

For shortcut Collatz on Z/2^t, the first t parity bits give a bijection of residues with binary words of length t. Inductively, for the two lifts of a fixed class modulo 2^t, all initial t branches agree, and after t iterations the values differ by 3^u (odd), where u is the number of odd branches within the fixed prefix. So the next bit uniquely distinguishes the lifts. In particular, for every finite t the proportion of seed classes avoiding the rival cylinder through t observed bits is the fair-bit avoidance probability, exactly, not a stochastic assumption about a fixed orbit.

Let A(z) count finite words avoiding w and B(z) count words whose first hit ends on their last bit. Appending a bit gives (1−2z)A=1−B. Appending w to an avoiding word gives z^19 A=(1+z^17+z^18)B: the first success overlaps the appended w by a border of length 19, 2, or 1, and the construction is reversible by deleting the appropriate final symbols. Hence
```
A(z) = (1+z^17+z^18)/(1−2z+z^17−z^18−z^19).
```
For a Haar-uniform dyadic seed, the mean number of observed bits until the first *completed* hit is A(1/2)=2^19+2^2+2=**524,294**. The two short borders cost exactly six bits of expected waiting time relative to the naive independent-window value 2^19. Direct prefix-automaton dynamic programming agreed with the rational generating function for every t=0,...,89.

## What this does not prove

Occurrence somewhere on a trajectory gives the local smaller rival for the hit site's starting value. It need not give a rival below the original seed before that hit. Also, a Haar-almost-sure statement says nothing by itself about any specified positive integer, much less all integers. For each k, [the old signed clock family](https://github.com/eliottcassidy2000/math/blob/629dbb776ca02d328c8bf1be8d4ff9612b09ebd6/research/hardy-principia-signed-collatz-exact-parity-clock-cost.md) gives positive plus-rail seeds with a no-drop prefix (110)^k that avoids w, so this detector cannot give a seed-independent bound on first hit. The overlap calculation can be reused for a larger finite bank of rival words; the unresolved step is forcing a hit or another certificate on positive-integer persistent ascents, not just over the dyadic phase measure.
