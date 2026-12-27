# The two Fibonacci roots on 55 slots and on 55 pairs

## The alternating and symmetric cases see different roots

The roots $8,-7$ of the degree-57 recurrence $x^2=x+56$ reduce to the two solutions of $x^2=x+1\bmod55$. The double root modulo 5 is 3 and the two roots modulo 11 are 8 and 4. Write a slot as $(e,m)=(z\bmod5,z\bmod11)$.

The residue 8 modulo 11 means one **negative inverse** golden step. Indeed [THM-4592, the eleven-squares Fibonacci torus](../../../01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md) identifies multiplication by 4 with one shift on the rational period-dividing-five points of the standard Collatz map. Its two nonzero orbits give the two square classes. The signed inverse $-4^{-1}=8$ exchanges them, while $8^2=9=4^3$ preserves them. This is a statement about the label action. It does not identify negation of a label with negation of the rational point.

On the entire slot set the two roots have signs
$$
 \operatorname{sgn}(8)=(-1)(-1)=+1,\qquad
 \operatorname{sgn}(-7)=(-1)(+1)=-1.
$$
Indeed both act by a four-cycle on the nonzero residues modulo 5. Modulo 11 the first gives one ten-cycle and the second two five-cycles, with odd replication counts in both coordinates. Each has order 20. Together they generate the full unit group, since the first generates its even half. All translations are even. By [the local sign theorem](SIGNS.md#every-leaf-distinguishes-the-groups-with-a-gap-of-56), at any leaf the multiplier 8 is realized by a word of local pentagons. The multiplier $-7$ is realized **if and only if** the root gives $S_{56}$. This works with any labeling of the 55 other leaves. Realization by a word is different from requiring compatible elementary maps [at all leaves](MOVING.md).

## The fourth powers rule out a fixed identification with pairs

There is a second 55-point set, the unordered pairs of eleven letters. Neither root and **no nonidentity power of either root** is an induced permutation on pairs, even after arbitrary relabeling of the 55 letters.

The fourth power of either root has order five and fixes five slots, since it is identity modulo 5 and nonidentity modulo 11. An order-five permutation of eleven letters has six or one fixed letters, hence fixes 15 or zero pairs. The tenth power of either root is an involution fixing eleven slots. An involution on eleven letters with $b=1,\ldots,5$ transpositions fixes
$$
 \binom{11-2b}{2}+b\in\{37,23,13,7,5\}
$$
pairs. These tests exclude every nontrivial subgroup of either cyclic group of order 20, since each contains a subgroup of order five or two. The action on pairs is faithful since intersecting two incident pairs recovers the shared point.

## A change of the five-step coordinate repairs the lift

Use the orientation from the [level-11 operator](../moore57_eleven_20261227/TORUS.md). The map
$$
 (e,m)\longmapsto\{m-9^e,m+9^e\}\ \subset\ \mathbb F_{11}
$$
is a bijection. The midpoint is unique and the half-difference is unique up to sign. The five powers of 9 are one representative from each opposite pair. For $c\ne0$ let $\lambda(c)$ be the unique exponent modulo five with $c=\pm9^{\lambda(c)}$.

The full affine action $x\mapsto cx+d$ on eleven letters now induces
$$
 (e,m)\longmapsto(e+\lambda(c),cm+d).
$$
This is affine modulo 55 by the Chinese remainder theorem. In particular:

| Letter multiplier | Raw Fibonacci slot map | Corrected pair action |
|---|---|---|
| $8$ | $(3e,8m)$ | $(e+3,8m)$ |
| $4=-7\bmod11$ | $(3e,4m)$ | $(e+2,4m)$ |

The two corrected maps multiply to $(e,-m)$, the reflection induced by negating letters. The original two multiply to $(-e,-m)$. In each correction only one of the five slices retains the same output slice, since $3e=e+\lambda$ has one solution. Hence **44 slots must change** under this specified midpoint and step convention. On the corrected action the golden shift by 4 is even, and the negative inverse by 8 is odd.

**Optimal common group.** For any bijection between the slots and pairs, the intersection of the affine group of the slots and the induced symmetric group on pairs has order at most **110**, achieved by the displayed correspondence. If its order is divisible by 11 it contains the order-11 translation subgroup, unique and normal in the slot affine group since the unit group has order 40. In the letter action this is an eleven-cycle group. A permutation normalizing that group has the form $x\mapsto cx+d$ after numbering by the cycle, giving the bound. If 11 does not divide the order, a factor of 25 is also impossible. The full slot affine group of order 2,200 has a subgroup of order 25 given by translations on the five-coordinate and order-five multipliers on the eleven-coordinate. This contains an element fixing five slots, excluded above. All Sylow 5-subgroups are conjugate, so none can lie in the intersection. Its order therefore divides 40 in this case.

This is the exact common action of largest possible size. It explains how the prime step coordinate can be carried along a path. The overlap obstruction shows why such a common action cannot suffice on every matching of a candidate graph.
