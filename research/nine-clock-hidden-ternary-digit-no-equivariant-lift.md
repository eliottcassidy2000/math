# The hidden first digit lifts to order three, but never equivariantly

Use the [complete degree register for the nine-clock](https://github.com/eliottcassidy2000/math/blob/9a47e19599874b3170ad0c1ba614b0235e57c023/research/nine-clock-complete-nine-adic-degree-register.md). Let T={y in (Z/9)^6: sum y=0}/<3*1>. Reduction gives T/3T=A_5(F3), the sum-zero six-label space, containing its constant line since 6=0 mod 3. Modding out that line gives the canonical four-dimensional K6 read.

## A nonsplit first-digit sequence
Under S6 there are exactly three submodules of the first-digit space: zero, the constants, and the whole space. If a submodule contains a nonconstant vector, subtract its image under a transposition of unequal coordinates. The resulting nonzero multiple of e_i-e_j and its conjugates span all sum-zero vectors. In particular the quotient by constants is simple, and the sequence with its constant line is nonsplit. One cannot choose a four-coordinate complement equivariantly even before lifting.

## The constant class has lifts, but no invariant lift at all
A perfect matching minus three copies of a chosen duad reads y=1-3(e_i+e_j) in T. It reduces to the constant first digit, and multiplying by 3 gives 3*1, hence zero in T: these are true order-three lifts, not merely order-nine lifts with the right residue. Changing the chosen duad changes the lift by an element of the four-dimensional second layer. In fact every one of the 3^4 lifts of that specific constant first digit has order three, since their differences lie in 3T and that layer has exponent three.

But T has no nonzero invariants, even for A6. If a representative y has invariant class, then any 3-cycle changes y by a constant multiple of 3*1. Its three fixed coordinates force that multiple to be zero, so y itself is fixed by all 3-cycles and is constant mod 9. The sum-zero equation then forces that constant to be divisible by three, which is killed in T. Thus this is an obstruction to **equivariant choice**, not an obstruction to an individual integral lift.

The difference between a solvable local-choice problem and a nonexistent symmetry-preserving solution is geometric here: the chosen duad is the required mark. This is a finite comparison model, not a construction of absolute shtukas or rational elliptic torsion.
