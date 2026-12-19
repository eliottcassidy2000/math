# What a Collatz-to-automorphism-tower reduction cannot forget

The finite abstract-loop problem is the one Simon Thomas states in [The Automorphism Tower Problem, chapter 5](https://sites.math.rutgers.edu/~sthomas/tower.pdf#page=108): can a finite group return to its isomorphism class after at least two steps without being fixed after one? This is not the same as asking whether the canonical conjugation maps return the marked elements. Hamkins's [transfinite termination result](https://arxiv.org/abs/math/9808014) does not settle that finite abstract question.

## A periodic parity mark cannot repair a single cyclic coordinate

Use the shortcut Collatz map T(n)=n/2 for even n and (3n+1)/2 for odd n. Suppose candidates are encoded as x_n=a^n b_(n mod m) at one group stage and y_n=c^n d_(n mod m) at the next, for some positive m. No homomorphism F can obey F(x_n)=y_T(n) for all n if c has infinite order. More precisely, for any target c of finite order the same condition forces c^(2m)=1.

Compare inputs n and n+2m. Their right markers coincide, so their quotient is a^(2m). The output exponents differ by m on even inputs and 3m on odd inputs, so the corresponding right markers also coincide. Thus F(a^(2m)) must equal both c^m and c^(3m), proving c^(2m)=1. If input and output use distinct mark periods take m to be a common multiple; the same argument works. This is not restricted to abelian groups: the equal right markers cancel before one touches the powers.

In particular, finitely many parity or wedge labels appended on the right to one common cyclic register cannot turn the canonical tower homomorphism into the Collatz step. A finite target can report agreement only by aliasing the two increments. Distinct branch coordinates or a genuinely nonhomomorphic readout are not excluded.

## Two invariants of every possible finite abstract loop

Write R(G) for the solvable radical and P(G) for the terminal derived subgroup (the perfect residual) of a finite group G. Put A=Aut(G) and I=Inn(G). The radical of I is characteristic in I, hence normal in A; conversely R(A)∩I is solvable normal in I. Hence R(A)∩I=R(I), and the central extension G→I gives R(I)=R(G)/Z(G). The canonical map therefore induces an injection G/R(G)→A/R(A).

If the radical-free quotients have equal order this injection is onto. Now A=I R(A), so Out(G) is solvable. Because A/I is solvable, P(A)=P(I): the terminal perfect subgroup of A lies in I, and the perfect subgroup of I lies in the terminal derived subgroup of A. Also the quotient map G→I takes P(G) onto P(I), with kernel Z(G)∩P(G). Thus whenever the first coordinate ties, the second coordinate in
```
(|G/R(G)|, −|P(G)|)
```
is nondecreasing. This pair is a lexicographic monotone for the whole finite-stage tower.

On a finite abstract loop both coordinates must tie at every edge. Consequently both G/R(G) and P(G) are transported isomorphically by conjugation around the loop; Out(G) is solvable at every stage and Z(G)∩P(G)=1. No nonconstant finite loop can contain a perfect group: if P(G)=G the latter equality means G centerless; Aut of a centerless group is centerless, and orders cannot fall along its conjugation injections. Equal orders around a cycle then force all maps to be isomorphisms.

This narrows the reduction target to changes in solvable normal or extension data that neither invariant remembers. It does not prove that such a loop exists or that Scott's finite towers are always eventually periodic.

## The separate escape obligation

For the accelerated odd-only Collatz map, “every odd seed reaches 1” is equivalent to “there are no nontrivial cycles and all trajectories are bounded.” A bounded trajectory is eventually periodic by pigeonhole. Thus a translation proving only that forbidden cycles correspond to abstract tower cycles misses potential divergent Collatz trajectories. One sufficient design would be a terminating target together with cycle reflection and a certified bound per encoded orbit; a priori finite *groups* do not give a finite set of reachable group types.

The linked [Group Steiner / Directed Steiner paper](https://arxiv.org/abs/2612.22610) studies finite connection problems and approximability. As a model for a finite check, a verified set of Collatz paths reaching 1 forms a directed witness tree after merging common tails. An approximation guarantee for connecting finite terminal sets gives neither a bound on all excursions nor a faithful automorphism-tower reduction.
