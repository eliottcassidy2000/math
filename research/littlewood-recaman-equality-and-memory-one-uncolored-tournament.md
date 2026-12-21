# A single uncolored tournament reads equality and retains the input bits

The [Recamán equality gate](https://github.com/eliottcassidy2000/math/blob/24561ca424fae2099666dba687399f9f98f864b6/research/heraclitus-recaman-tournament-equality-gate-and-tower-variants.md) computes a branch but forgets its inputs in the output group. The [private-prime register](https://github.com/eliottcassidy2000/math/blob/379117ceaa893effd2216b93d1f94fd57324f40b/research/lagrange-automorphism-tower-recaman-tournament-membership-register-and-halting-variants.md) retains inputs without computing a branch. These can be made simultaneous: one finite uncolored tournament has an automorphism group that keeps **a full indexed bitmap and independently indexed equality tests**. Each bit can still be read one ordinary group Aut step later. Building the tournament does not require testing those equalities.

## Any odd prime gives its own equality port

Let C_p be the carousel tournament on Z/p, with x→x+d for 1≤d≤(p−1)/2. Its out-neighborhood of 0 and in-neighborhood of 0 are transitive, so any automorphism fixing 0 fixes both in their intrinsic orders. Translations thus form the entire group. Start with two rigid tournament words X and Y of the same positive size s (for example, ordered joins of the five-vertex blocks in the equality-gate note). Substitute X at one carousel vertex and Y at all others. Cross-fiber edges follow the carousel.

The fibers are intrinsic, even when the words themselves are not strongly connected. Compare the symmetric difference of the full out-neighborhoods of two vertices. In one fiber its size is at most s−1: differences are internal, and at least one of the two tested vertices is absent from both sets. In different fibers it is at least s: two carousel vertices have the same outdegree but one of them beats the other, so there is some *third* fiber where their directions differ. That whole fiber contributes. Hence distance <s recovers exactly the carousel fibers. Each within-fiber automorphism is trivial, and the allowed base rotations are exactly those respecting the word types. The full group is therefore C_p if X≅Y and trivial otherwise.

## Independent branches and memory on the same board

Assign a distinct odd prime p_i to each indexed memory bit or equality output. For a memory bit use the equality port on its rigid bit word and a fixed word for one. For any equality query use its two actual input words. Join all resulting ports in a fixed linear order. Each port is strongly connected, because its carousel base is strongly connected and the fibers are nonempty. Thus the ports are exactly the ordered strong components, and no automorphism mixes them. The outcome is
```
Aut(board) = product of C_(p_i) over precisely the true indexed bits.
```
For a Recamán state bounded to a finite window, choose ports for the visited bitmap and for equality of the proposed subtraction with each visited address, or choose the separate membership port joining several gates of the same prime (at most one can succeed since the visited set has distinct addresses). Keep also the clock and head bits if those were not supplied externally. For a nonnegative trial, membership is a Boolean OR of the designated equality outputs. A negative trial remains an explicit sign check. This describes a static state-and-branch read, not an implementation of the next visited-set write.

Choose p_i as in the private-prime register, with a private odd divisor q_i of p_i−1 that divides no other p_j−1. Then the same list of true bits is recovered after the **next ordinary group** automorphism step, by divisibility by q_i. This is a genuine coexistence of memory and a branch receipt, but there is still a user of that receipt outside the group: no ordinary automorphism step has been shown to change the head, touch the selected visited address, and prepare a fresh branch test.

## Small finite checks

For p=3,5,7,11 and all two distinct carousel vertices, a direct edge scan finds a third vertex seen in opposite directions. The lower bound above is sharp at adjacent carousel vertices (exactly one differing third fiber), so using a threshold ≤s instead of <s would not justify fiber recovery uniformly. All results concern automorphism groups of finite tournaments or one subsequent group step; they do not establish the fixed finite-group halting conjecture.
