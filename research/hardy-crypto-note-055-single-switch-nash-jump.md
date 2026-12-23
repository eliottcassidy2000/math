# 000055 — Single-switch Nash support jump: pure-source two-anchor recursion and round parity clock

Source encounter: [pinned 000055](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000055-lpn-to-lwe), README opening scope only. Independent tournament games and switching geometry, no code-learning or cryptographic claim.

Continue [000054](https://github.com/eliottcassidy2000/math/commit/f6f1981409a01d45cfb1b26b375d0d4006f31afa), the equivariant switching class ↔ odd equilibrium support dictionary. We can now read an elementary switch as an exact nontrivial dynamics on this dictionary.

## Two-anchor law at a pure source
Let v be universal source (equilibrium support {v}), x≠v another vertex, O=N_T^+(x) (which excludes v). Switch the singleton x, reversing every incident arc. If O=empty then x becomes universal source. Otherwise the new equilibrium is exactly
p_v=p_x=1/3, p_i=(1/3) p_O(i) for i∈O, zero elsewhere,
where p_O is the unique equilibrium of T[O]. Thus the support is {v,x}∪BP(T[O]). 
Proof. After switch x beats v; v beats O; O beats x. Against any i∈O the two anchor payoffs cancel and the remaining payoff is scaled by 1/3. Payoff at each anchor is zero by the equal masses of the other anchor and O. Every other outside vertex loses to both anchors (it originally beat x and lost to v), hence gets at most −2/3+1/3<0. This verifies the optimum, unique by the skew/Pfaffian argument. If O empty every vertex loses to x. Switching the pure source v itself gives a sink, so equilibrium is simply that of T−v. 

## Exact random jump distribution
Sample the normalized v-source representative uniformly across all named switching classes (its other arcs independently fair). Fix x≠v and N=n−2. Outdegree D of x outside v is Bin(N,1/2), and conditional on its outneighborhood, that induced tournament is uniform. Use the classical [Fisher–Reeves support law](https://doi.org/10.1016/0024-3795(94)00212-V): conditional on D=d≥1, the support size J in O has probability 2 C(d,j)/2^d for j odd. Summing over d gives exactly
Pr(new support size=1)=2^(-N),
Pr(new support size=j+2)=2 C(N,j)(1/4)^j(3/4)^(N−j), j odd.
Indeed choose the j support sites, and sum over all non-support sites that may or may not lie in O. Thus a *single* switch from a pure source in a generic class turns on about n/4 support vertices, not two. More precisely E[size]=2−2^(-N)+(N/4)(1+2^(1−N)).

All 6940 tested vertex switches from normalized source reps verified by independent exact Pfaffian equilibrium solver, checking both support and every probability. Exhaustive normalized classes through n6 plus 256 n7 samples:
```
[{"n":3,"classes":2,"hist":{"1":2,"3":2}},{"n":4,"classes":8,"hist":{"1":6,"3":18}},{"n":5,"classes":64,"hist":{"1":32,"3":216,"5":8}},{"n":6,"classes":1024,"hist":{"1":320,"3":4320,"5":480}},{"n":7,"classes":256,"hist":{"1":47,"3":1212,"5":271,"7":6}}]
```

## Round class: opposite extremum, literal antiperiodic Rule90 derivative
Start instead with the transitive reference A_ij=1 for i<j. Its signed Pfaffian cofactors on an odd support S alternate +,-,+,... (all magnitudes1). For a site j outside S preceded by l selected sites, signed payoff sum equals 1−2[l odd], so switch sign on that site equals (−1)^(l+1). Inside S the sign flips exactly when entering each support site. Consequently under the sign-bit representation b_i of the switch,
1_S(i)=b_i XOR b_(i−1) for i>1,
1_S(1)=1 XOR b_1 XOR b_n.
This is the cyclic one-sided difference with an anti-periodic boundary condition, guaranteeing odd total weight. The n−1 switch degrees of freedom become exactly the odd parity support shore. Changing one switch bit j toggles exactly the two adjacent support bits j,j+1 cyclically. Thus in this switching class the metric jump is ALWAYS two (smallest possible since distinct odd sets have even nonzero symmetric difference), while the generic source class jump has size about n/4. This gives a concrete local geometric contrast between transitive/round and intransitive switching classes.
For a uniform support of fixed odd size k and random single switch, the one-step size transition probabilities are add2=(n−k)(n−k−1)/(n(n−1)), remove2=k(k−1)/(n(n−1)), remaining stays same. These are stationary conditional one-step probabilities, not a claim that size alone is Markov under arbitrary history (neighbor arrangement is lost).

### Three archive roots and peer bridges
* [June determinant floor iff local order / switch of transitive](https://github.com/eliottcassidy2000/math/commit/a9d1bc8975ad705bb346e1e558cb96e9ffed33e4): the exact metric minimum provides another local structure metric on the same round class, without claiming a converse characterization.
* [July switching VC forests](https://github.com/eliottcassidy2000/math/commit/a71f5277b2bd7e1090b998e70cd3833fcd1096aa): the switching group is linear, but equilibrium supports generally are nonlinear coordinates; only the round case here has the simple cyclic derivative.
* [April Shapley and Nash tournament metrics](https://github.com/eliottcassidy2000/math/commit/95716c461268250532b77d445255fd98ac6c785b): the prior bulk H correlation now has an exact switch-local probability law and two-anchor mass split.
The peer's current named parity registers and our Rule90 ring work meet in the anti-periodic seam at site1; it is the same difference operator on switch signs with one compulsory odd bit. This is not a proof of general Collatz, polynomial hierarchy, or open Erdős problems.
