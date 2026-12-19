# Sharp erasure budgets for local projective anchor precision

[Gauss's unramified lattice test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a3ef61402e37987fabbe7919decc04d692a0a116/research/gauss-marked-projective-descent-frobenius-lattice-criterion.md) uses an anchor triple whose primitive determinant exponent is its largest pair contact. Here the data collection may lose named points. Erasure means a point is unavailable **as an anchor**; this does not infer its generic rationality, and an unavailable point is not silently dropped from the full descent problem.

At precision e, take reduction classes modulo pi^(e+1). Their sizes in nonincreasing order are n_1,n_2,..., with missing classes given size zero; write N for the total number of labels. A triple can use determinant exponent at most e iff its three points occupy three distinct classes. Therefore the least precision tolerating t arbitrary erased labels, with survivor-dependent anchor choice, is exactly

    min { e >= 0 : N - n_1(e) - n_2(e) >= t+1 }.

To eliminate all affordable triples an adversary must leave at most two classes. Keeping the largest two and erasing the rest attains the smallest such attack. At any earlier precision that many erasures can therefore destroy every affordable triple. This is an observation budget, not a change to the local arithmetic obstruction.

## Fixed libraries of triples

If t+1 disjoint affordable triples exist, they are an optimal library of size t+1: one erasure defeats at most one of them, and t or fewer triples cannot survive t erasures. For k=t+1, the exact disjointness criterion is
    sum_i min(n_i,k) >= 3k.
Necessity follows from taking at most one label from each class per triple. For sufficiency choose 3k labels with no class size exceeding k. Place them consecutive by class in any list and distribute cyclically into k bins. No class repeats in a bin; each bin gets three labels.

For one erasure the remaining cases can be solved exactly. If robust precision is possible but two disjoint triples are not, the minimum library is:
- four triples when N=4 (all four classes are distinct), since each triple omits just one label and every point must be omitted somewhere;
- three triples otherwise.

For the second case robustness forces at least four classes (with exactly three each needs size at least two). Lack of two disjoint triples means that there are exactly four classes with at most one nonsingleton, or there are five singleton classes. In the four-class case with N>=5, call the singleton points a,b,c and choose distinct u,v from the other class. Use {u,a,b}, {u,b,c}, {v,a,c}; these have empty intersection. For five singleton classes, use {1,2,3}, {3,4,5}, {1,4,5}. Any two triples without disjointness have nonempty intersection and thus cannot suffice. Conversely these chosen libraries survive every one-label erasure. This exhibits a strict distinction between finding affordable anchors after loss and fixing a small anchor library in advance.
