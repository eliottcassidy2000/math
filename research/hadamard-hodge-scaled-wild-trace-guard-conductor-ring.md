# All scaled wild ternary guards have square-zero conductor differences

Alongside the [scaled return-group table](shannon-hodge-wild-cubic-all-depth-scaled-trace-guards.md), there is a simple all-depth **ring** formula, extending the [one-rung conductor rings](hadamard-hodge-wild-three-abstract-conductor-ring.md). Let O be a totally ramified cubic integer ring at 3, d the different exponent, τ=Tr/3, and K=ker τ. Take
```
J=3^e K + 3^s Z₃,   e≤s≤2e+a,  e≥1,
a=1 at d=5 and 0 otherwise.
```
This inequality ensures J is a nonunital subring by the trace content computation. Consider the scalar-glued order R={(u,u+w):u∈Z₃,w∈J} in Z₃×O. The same answer applies to the triple if its middle scalar is independently glued mod 3^b with b≤s: the middle scalar is then invisible modulo the conductor.

Put t=s−e and E=max{3e,3(s+1)−d}. The conductor is (3^s,π^E) by the trace-dual argument. Its quotient ring is canonically a split square-zero extension of Z/3^s by J/π^E. With cyclic factors written by exponents their two slots are
```
t=0: trivial for all d
d=3, t>0: (t,t)
d=4, t>0: (t−1,t)
d=5, t>0: (t−1,t−1).
```
The action of the base on the two factors is ordinary integer scalar multiplication; the product of any two elements of the difference ideal is zero.

For the conductor formula, the cubic coordinate ideal must lie in 3^e O and its trace must lie in 3^(s+1) Z₃, so it is the intersection of 3^e O and 3^(s+1) times the inverse different. The isolated scalar shore contributes precisely the scalar part 3^s. Since E≤3s, the diagonal scalar gives the asserted section. For d=3,4 the inequality E≤6e ensures J²⊂π^E. For d=5 and s>e, trace duality gives τ(πO)⊂3Z₃, while Newton sums in a uniformizer basis show K⊂πO. Thus J⊂π^(3e+1), whose square is contained in π^E because E≤6e+1. At s=e, J=3^eO and the difference ideal vanishes directly.

For the two additive slots, divide by 3^e: the calculation becomes (K+3^t Z₃)/π^(E−3e). At t>0, the denominator is 3^tO for d=3, yielding the first pair. At d=4 it is 3^(t−1)π²O and at d=5 it is 3^(t−1)πO. Modulo 3^tO these contribute one or two independent primitive vectors in K/3K, scaled by 3^(t−1): the needed trace vanishing modulo 3 follows from Tr(π^iO)=3^floor((i+d)/3)Z₃, with i=2 or 1 respectively. Discarding them gives the other two pairs.

This is a statement about abstract coefficient orders. The above quotients can agree while their embeddings or unit actions differ. No claim is made that every scaled guard occurs on a Mumford model.
