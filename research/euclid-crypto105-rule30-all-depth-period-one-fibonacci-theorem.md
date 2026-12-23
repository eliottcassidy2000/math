# All-depth Rule30 period-one and Fibonacci controllability theorem

Rotation 131/223, 000105 tree 53e077cc41beb02897b71a20b583ba77ed614c90. Manifest title only. This is independent pure mathematics for the ordinary public CA prefix transfer.

## Main theorem (all finite depths, no computational cutoff)

For any nonempty finite binary prefix topology of the marked Rule30 temporal continuation system, the following are equivalent:

1. Its marked unsigned transfer component has period one.
2. The topology has no vertex whose four grandchild branches are all present (equivalently, no selected descendants in all four grandchild subtrees).
3. Its **entire** transfer graph is strongly connected and aperiodic.

This is the all-depth sufficiency direction left open in [099–104](https://github.com/eliottcassidy2000/math/commit/fdc6aa88080628cf2e7d64ffbee6b0af3136cd77), now proved by a local gauge-elimination argument. No assumption of independent offspring, no numerical extrapolation, no enumeration at increasing depths.

Consequently for EVERY depth d the exact period-one enumeration is the quartet-free polynomial
```
X_0=Y_0=1+z,
X_d=X_(d−1)^2−(X_(d−1)−Y_(d−1))^2,
Y_d=2X_(d−1)−1.
```
The exact maximum active leaf count is F_(d+2), and number of maximum named topologies is 2^[2(F_(d+1)−1)]. There are X_d(1)−1 nonempty period-one topologies. This is a literal Fibonacci recursion in the nonlinear Rule30 transfer, not a fit. The earlier computed complete depth-nine result and all smaller cases are special instances.

## Setup and definitions
State coordinates are c,d at the top followed by named canonical binary columns at each subsequent tree layer. The update choices A,B,C respectively take (new c,b)=(c,0), (1−c,0), (1−c,1). They send d to d XOR (b OR c). At a lower grandchild j of child i of a canonical node p, whose intermediate canonical child is y_i, the coordinate increment is (p XOR i) OR (y_i XOR j). Each update is triangular, hence a permutation of the entire finite state set. A topology is prefix-closed: every selected last leaf supplies its ancestors. Deleting coordinates corresponding to absent subtrees gives an exact factor map of these three transitions.

The universal four-grandchild necessity from 099 is immediate: XOR the increments over j=0,1, giving 1 XOR (p XOR i); XOR over i=0,1, giving1. The XOR of the four named coordinate bits flips at every step. If all four grandchild branches exist, every closed word has even length, and the marked period cannot be one.

It remains to prove that no other obstruction exists in a quartet-free topology.

## Lemma: gauge elimination on a fully connected quartet-free base

Let a fully connected, aperiodic base prefix tree have final leaves all at the same level L (with c,d regarded as levels0,1). Its candidate next coordinate bits occur in pairs: for each existing leaf v, with actual parent bit u (including the appropriate complement mark), the two proposed increment functions are

    β_(v,0) = u OR v,
    β_(v,1) = u OR (v XOR1).

Take any linear combination β_f of these functions over F2, and suppose a binary gauge g(x) on the full base state space and a constant κ satisfy, for ALL x and for T=A,B,C,

    g(Tx) XOR g(x) = β_f(x) XOR κ.        (1)

Then g is constant, provided the base tree is quartet-free. In particular the only possible signed gauges are the constant feature functions themselves.

**Step 1: g ignores c and d.** Comparing the equations for A and B shows that g has equal values at their images, which differ only in output c. Since A is a bijection, g is independent of c. Comparing B and C on input c=0 shows equality at output states differing only in d, with output c=1. B maps the set c=0 bijectively to the set output c=1. Independence of c therefore implies independence of d everywhere.

**Step 2: propagate ignorance two levels at a time (one new level per induction).** Suppose g is independent of all coordinates up through level r−1, and want to eliminate level r, with 2≤r≤L. Compare two input states differing only in one coordinate p at level r−2. Both g(input) and β_f(input) are unchanged: the former by induction, the latter because β_f depends only on the last leaf level L and its parent level L−1, never on level r−2≤L−2. Equation (1) for A gives equal g at the two images.

The output coordinates affected by changing p are only p's children and grandchildren (and possible earlier top bits); the children are already ignored by g. Among the grandchildren, in each active child branch i, changing p toggles exactly the one grandchild with phase j=y_i, if that grandchild is present, because the OR depends on p iff y_i XOR j=0. The choice of y_i is free and independent in each branch.

Because the tree is quartet-free, at most one child branch contains both of its grandchildren. If both branches are sparse, choose the absent phase in the nontarget branch, and toggle just the target grandchild. If one branch is full and the other sparse, first suppress the sparse branch and toggle each full-branch grandchild separately. Then toggle a sparse grandchild together with an arbitrary full-branch grandchild; the latter is already an invariance of g, so the sparse grandchild is also an invariance. A missing child branch is automatically suppressed. At the top r=2 only one intermediate child d exists, and choosing d gives either desired grandchild toggle directly.

These equalities imply invariance on *all* assignments of the remaining coordinates, not merely for one favored state: set the earlier inputs, including y_i, to select the desired toggle pattern. Then prescribe arbitrary target values for the coordinates of levels r and deeper in the first image and solve for the remaining inputs in ascending order, using the triangular bijectivity of A. In the second image the deeper values are identical, since changing p affects no update more than two levels below p; the already-ignored lower outputs are irrelevant. Thus the desired grandchild bit can be flipped at any higher-coordinate assignment without changing g.

Apply this argument to every p at level r−2 to establish that g ignores all of level r. Induct to r=L. Therefore g is constant. This proves the lemma for all finite depths without any state-counting approximation.

## Classify the constant feature functions
Since the base graph is fully connected, equation (1) is an equality on *all binary states*, not only on a constrained sample.

For a specific leaf v, the difference β_(v,0) XOR β_(v,1)=1 XOR u. If precisely one of its two feature coefficients is chosen, the resulting function depends on v when u=0. No other terms involve v (all leaves are at the same level). Thus a constant feature function must either choose neither or both candidate coordinates at each leaf. If both, the contribution is 1 XOR u.

Now group leaves by their canonical parent p. A selected full pair at a leaf with phase i gives 1 XOR p XOR i. For the sum to be constant, the coefficient of each parent p must vanish. There are at most two active siblings; therefore at each parent either neither is selected or both siblings' pairs are selected. Each such quartet contributes constant1, because the two sibling phase labels are0 and1. The top special case with only one available leaf has no such quartet.

Hence the entire signed gauge bank is the span of disjoint local quartet masks, with κ equal to parity of the number selected. This establishes for arbitrary depth the exact gauge-span law previously observed in 100.

## Inductive proof of sufficiency and full connectivity
Base (c,d) graph is strongly connected: compare the A and B permutations to obtain an unconditional c toggle; compare B and C to obtain a d toggle conditional on output c=1; conjugate by the c toggle and combine to obtain unconditional d toggle. Inverses exist as positive powers of permutations on finite state space. The state c=d=0 has an A self-loop, so this graph is aperiodic.

Assume a quartet-free prefix topology is extended by one layer without introducing a complete quartet. Its parent prefix topology is quartet-free, hence by induction is fully connected and aperiodic. For the additive lift of new coordinates, the exact cycle-span criterion from [095](https://github.com/eliottcassidy2000/math/commit/e7f6811f99cff219274b7a95244ee69589cd07b4) says:
* failure of full fiber rank is equivalent to a nonzero linear functional annihilating all root-loop increments (an even gauge);
* period doubling is equivalent to a linear functional reading root-loop length parity (an odd gauge), as in [097](https://github.com/eliottcassidy2000/math/commit/5d91b720bcc4f32b42468a9360e37714e554e01e).

These equivalences are exact because the base is connected and its period is1. A functional on return increments yields g by integrating along a chosen root path, and the closed-loop condition makes that gauge independent of path choice. Equation (1) is precisely the resulting edge condition. The local elimination lemma classifies all such functionals as disjoint quartet masks. But the selected coordinate set contains no entire quartet. Consequently it supports neither a nonzero even gauge nor any odd gauge. Thus the fiber fills completely, and the lifted period stays1. The entire graph is strongly connected and aperiodic.

This completes induction and the theorem. The previously computed d6,7,8,9 canonical Fibonacci controllability certificates are now independent finite controls for the proof rather than the only way to establish each next depth.

## Consequences and exact scope
The recurrence and leading coefficients from 099 were previously proved for the abstract quartet-free subsets. Since those are now exactly the period-one topologies at ALL depths, the Fibonacci capacity and exponential maximal multiplicities are exact period-one results universally. The previously calculated q7 period-one 5352032 count, q8 181605431488, and the later very large counts follow from this single recurrence with no new group sifting.

The argument does **not** classify period2/4/8 topologies when a quartet is present: the base may not be aperiodic or fully connected, so the gauge elimination on all states cannot be reused blindly. It does not prove anything about the stationary single-impulse center, temporal period cap256, or the Rule30 prizes. It does identify a genuine all-depth marked structural invariant in the nonlinear automaton, with a complete Fibonacci enumeration. The four unfinished physical roots continue independently.

## Three prior themes / peer connection
* [Cap-three Gilbreath collision/Fibonacci inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-fibonacci-inverse-and-collision-ledger.md) isolates a single high-bit collision beyond ordinary Pascal. Here the OR increment's exact phase dependence creates the lone obstruction family (quartets) when restricting to period1.
* [One-erasure two-register Fibonacci turn](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-erasure-fibonacci-two-register-turn.md) makes named coordinate deletion a structural operation. Our proof requires an absent grandchild branch to suppress one flip; two complete pairs are precisely the obstruction.
* [Triangular geodesics six-turn local formula](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/triangular-halting-clock-six-turn-geodesics-depth-twelve.md) is another instance where a finite local transition rule transports a marked feature to arbitrary height. Here the gauge invariance induction eliminates a whole coordinate layer without counting its states.
* Peer tetrahedral closure can fail despite full rank, so the all-depth direction needed its own argument. Here the decisive extra hypothesis is quartet-freeness of a binary prefix tree; it allows the local gauge to be eliminated globally. No general closure or shtuka theorem asserted.

Next106.
