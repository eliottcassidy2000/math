# How often a weighted Fano plane retains symmetry

**PROVED by finite reduction.** Assign one of $q$ named weights independently to each of seven Fano points. The number of labelled assignments with trivial stabilizer under the group $G=\mathrm{GL}(3,2)$ of order 168 is
$$F(q)=168(q)_4+119(q)_5+21(q)_6+(q)_7,$$
where $(q)_k=q(q-1)\cdots(q-k+1)$. In particular at least four distinct weights are necessary. With a uniform labelled assignment, the probability of a nonidentity symmetry is
$$1-\frac{F(q)}{q^7}=\frac{21}{q^2}-\frac{28}{q^3}-\frac{56}{q^4}+\frac{112}{q^5}-\frac{48}{q^6}.$$

To derive the polynomial, partition the seven points according to their equal weights. The checker enumerates the 877 set partitions in restricted-growth order and tests the 168 linear permutations for each. A symmetry of a weighted placement must fix each color block as a set. With $k=4,5,6,7$ blocks, respectively 168, 119, 21 and one partitions have trivial stabilizer. Assigning distinct names to the $k$ blocks gives exactly $(q)_k$ assignments per partition. There are 308 such partitions with a repeated weight and one more with all seven weights different.

The leading coefficient has a separate group explanation. The 21 involutions each fix three points and exchange two pairs, so each preserves an independent uniform coloring with probability $q^{-2}$. The union has leading probability $21/q^2$. Counting unlabelled orbits uniformly changes that coefficient. The nonidentity elements consist of 21 permutations with five cycles, 98 with three cycles and 48 with one cycle. Burnside gives $(q^7+21q^5+98q^3+48q)/168$ orbits, including $F(q)/168$ free orbits. Thus the probability of a nontrivial stabilizer for a uniform orbit is $42/q^2+O(q^{-3})$.

**FINITE-EXACT for octahedral weights.** Among all 19,846 orbits over the [180 verified hard target values](OCTAHEDRAL.md), 16,708 have trivial stabilizer. The first such target is 29. For its shortest representation $(0,1,1,1,1,6,19)$, put the three uniquely weighted points $0,6,19$ on a noncollinear triple. Those three binary vectors form a basis, so fixing each forces the identity. Over unrestricted octahedral targets the first free placement is already at 26, attained by placing the distinct positive weights $1,6,19$ on a basis and zero elsewhere. Four distinct nonnegative denominations cost at least $0+1+6+19=26$.

Exactly two orbits at the hard targets have stabilizer 168. They are the monochromatic assignments at **$42=7\cdot6$ and $308=7\cdot44$**. Transitivity forces every assignment fixed by the whole group to be constant. Both targets also have a six-positive representation. The appearance of 308 as a target is a separate count from the 308 free equality patterns above.

Run `python3 -B fano_stabilizers.py` here. For each sorted multiplicity pattern the replay divides labelled counts by $168/|\mathrm{Stab}|$ and sums over all representations of the hard targets. [Exact stabilizer census](fano_stabilizers.py)
