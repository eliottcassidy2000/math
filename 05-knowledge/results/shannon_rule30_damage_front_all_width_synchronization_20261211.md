# The surviving Rule 30 damage front synchronizes at every width

December 11, 2026. This extends [Hadamard's three-bit law](https://github.com/eliottcassidy2000/math/blob/cfb083387410b54526c5f66aed0b088d2b20ef74/05-knowledge/results/hadamard_rule30_ambiguity_three_bit_damage_front_20261211.md) and Euler's exact five-bit clock. The probability here is conditional on survival of the extreme difference, with a fair input tape, not the fixed single-seed cone.

**Theorem.** For each fixed width, the two-copy front driven by complementary fair bits has a unique limiting damage-word law and exponentially forgets arbitrary initial inner bits. The laws are consistent in width. More strongly, at physical depth w the first 2m+2 bits differ in total variation from their stationary damage law by at most C(m+1)2^m/(w-m-1), for w>m+1 and a universal C. Thus a whole front of width 2(1−ε)log₂w has a common stationary approximation with vanishing error for every fixed ε>0. This asserts joint approximation of the prefix, not independence of its bits.

## The diagonal clock

Number the extreme site 0 and write x_j(t) for one copy. Set x_0(t)=a_t, x_{−1}(t)=0, and for j≥1 use x_j(t+1)=x_{j−2}(t) XOR (x_{j−1}(t) OR x_j(t)). The primed copy uses 1−a_t. Under the shield event, a_1 through a_{w−1} are fair and independent of the initial downstream bits. Define E_k(s)=x_{2k}(s+k), O_k(s)=x_{2k+1}(s+k+1), and O_{−1}=0. In what follows '+' is XOR. The update, computed in increasing k, is

    E_0(s)=a_s
    E_k(s)=E_{k−1}(s)+(O_{k−1}(s−1) OR E_k(s−1)),  k≥1
    O_k(s)=O_{k−1}(s)+(E_k(s) OR O_k(s−1)).

Every diagonal index is thus readable from the past and one new common bit; the s=0 state uses no a_s with s>0. One physical front uses several adjacent diagonal states, not just one.

## The forcing lemma

An even bit E_k is permutative in the new input a_s. For the odd bits, let y_i=1+O_i in the old state, and take the difference of the two possible new y vectors from input 0 and 1. The difference is Cy, where C is the lower-triangular prefix-sum matrix over F₂. This is because the difference at position i equals the previous odd-position difference plus y_i (the gate for dependence on E_i).

**From any state with O_k=0, some word of length at most k+1 brings O_k to 1.** If every word through length h leaves O_k at zero, then the row functional e_k C vanishes on y at every state reached in fewer than h steps: both next values must agree. Taking differences of immediate successors repeatedly shows e_k C^r y=0 at the initial state for r=1,...,h. In dimension k+1, (C+I)^{k+1}=0; its constant term I expresses e_k y as a linear combination of those k+1 readings. For h=k+1 this contradicts e_k y=1. This argument allows arbitrary initial E bits and does not require them to be distributed as on a stationary orbit.

## Coupling and rate

Couple two different initial states of the *pair* process using the same random future input (and its complement in each primed copy). A matched prefix in order E_0,O_0,E_1,O_1,... stays matched within each comparison. Force E_k(s)=1 once to couple O_k(s), after the lower levels have coupled. From matched O_k, bring it to 1 once to couple E_{k+1} at the following step. Treat each copy in succession, preserving already matched positions. These operations take finite expected time uniformly over initial states. At level k, an even-bit forcing step has success probability 1/2, while disjoint blocks of k+1 inputs give probability at least 2^{−k−1} of visiting O_k=1. Summing gives expected time ≤C(m+1)2^m. This gives TV contraction to zero by coupling, and hence uniqueness on the finite state space. Uniformly repeating blocks of twice this time bound (rounded up) gives a geometric tail by Markov's inequality. At physical depth w, the earliest diagonal index needed for the front is w−m−1; couple by then. The finite-horizon damage law can be compared to the stationary chain without using a_w for a downstream bit: only the extreme discrepancy at depth w is read, and it is fixed as 1. Projection preserves the same stationary readout in all widths, since the diagonal update is triangular. Algorithmically the stationary law is a rational finite-state calculation followed by the indicated staggered readout.

One can also build a deterministic universal reset word for the pair by forcing the two copies in turn. At each stage the forcing search uses the common already synchronized lower prefix and not the unsynchronized higher bits. This gives an O(m²) upper bound for reset length. A table of short reset words is not needed for the asymptotic theorem.

Finite corroboration: backward reachability on the complete diagonal state spaces through k=10 gives worst reaching times 1,2,2,3,2,3,3,4,3,4,4. The values are smaller than the theoretical k+1 bound once k≥2 in this range. The theorem does not use the finite census.
