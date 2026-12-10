# A prime bank realizing every scalar-blind central subspace obstruction

This extends [Fermat's arithmetic Heisenberg twins](https://github.com/eliottcassidy2000/math/commit/9f082d3f23fa0de88a26388daf6d89384a94833e) using the same Scholz–Reichardt and joint local-duality criteria. Fix an odd prime ell and a nonabelian finite group P of class two and exponent ell. Put D=[P,P], an elementary abelian central group.

There is one finite marked bank of pairs of rational primes such that for **every** subspace W≤D a choice from the bank gives a regular P-marking over Q with these properties:

* The inflation of every scalar class in H²(P,F_ell) is zero, for every choice.
* The marked abelian extension and the abstract marked ramified decomposition/inertia profile are the same for all choices. The paired rational residue-characteristic labels themselves need not agree.
* For every normal U with P/U nontrivial, the quotient's arithmetic descent exponent is 2 exactly when W≤U, and 3 otherwise. The trivial quotient has exponent 1.

Thus the entire lattice of subspaces of D appears as different quotient obstruction data, despite identical scalar class tests. The zero-subspace realization gives the same Habiro upper bound after pullback as in the good twin; no nonzero W is proved to survive there.

## Which central lines are scalar-blind?

In any scalar central extension by C_ell, choose lifts X,Y of elements of P. The extension has class at most three, and the triple commutators belong to the central kernel. Since P has exponent ell, X^ell is central. The class-three formula for [X^ell,Y] therefore gives [X,Y]^ell=1: its triple factor has exponent binom(ell,2), divisible by ell. The commutator subgroup of the extension is abelian since the weight-four commutators vanish. Products of lifted commutators consequently have order dividing ell as well. Every nontrivial z∈D admits an order-ell lift in every scalar central extension; restriction to its cyclic line is always zero.

Conversely, if a central order-ell element z is outside D, choose a linear character P/D→F_ell nonzero at z. Pull back the nonsplit extension C_(ell²)→C_ell along this character. Its restriction to the line of z is nonzero. Thus, among central lines in these groups, scalar blindness holds **exactly** inside D.

## One bank, all choices

Use the high-congruence base realization L of P as in Fermat's note, with cyclic inertial decomposition groups and all their cyclic lifts possible. For each one-dimensional line in D reserve two new primes q_+,q_- and their cyclic degree-ell characters. They must both split in L, be 1 mod ell, and satisfy q_+≡1 mod ell² but q_- not≡1 mod ell². Also require that each new character vanish locally at every old ramified prime and at every other new prime, including the other member of its pair.

Construct the bank sequentially. The next q splits in L and all earlier character fields by Chebotarev. Require it to split in the cyclotomic Kummer field of the rational radicands consisting of ell, old ramified primes, and all earlier selected primes. That makes the new character trivial at those earlier primes by the same residue-power condition as in the twin proof. The new ell²-cyclotomic Frobenius can be chosen independently: over Q(mu_ell) the Kummer group transforms by the nontrivial scalar cyclotomic action, while the compositum of the base and earlier character fields, and the extra cyclotomic degree-ell field, has trivial conjugation action on its Galois group. The base and earlier fields are unramified at ell and hence disjoint from the extra cyclotomic layer (their degree-ell compositum remains unramified there). This is precisely the disjointness argument of the linked twin construction, now with a growing finite set. New inertia at each q also certifies independence from all earlier character fields and L.

Fix a nonzero representative of each line. Twist the base P-map by the product of the chosen central characters with these representatives. Surjectivity follows from the disjoint character fields and L. At each selected q, the local quotient is just that marked cyclic line; all other twists vanish there. Its next cyclic lift is obstructed precisely for the minus choice. At old ramification there is no change. Use minus choices for the lines inside W and plus choices elsewhere (using minus only on a spanning set would give the same quotient data). All scalar classes remain zero by the restriction criterion above and the scalar local-global test. For P/U, the bad local directions are exactly the images of those minus lines; their joint local obstruction vanishes iff they all disappear. This is equivalent to W≤U and gives the exponent formula by the cited local-duality theorem.

As a smallest multi-axis example, take P to be the product of two Heisenberg groups over F_ell. The two coordinate commutators span D of dimension two. The zero subspace, the ell+1 lines, and the whole plane give ell+3 distinct quotient obstruction patterns on the same abstract ramification profile. For ell=3 this gives six patterns. This counts marked quotient signatures, not unmarked isomorphism classes of fields.
