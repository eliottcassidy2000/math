# The full uncolored exterior group has order dividing 21 or 5

**PROVED, conditional on completion.** Let $A=\operatorname{Aut}(L)$ for the bare 53-branch exterior in [the angular reading theorem](MOORE.md). Then
$$
                     |A|\in\{1,3,5,7,21\}.
$$
At order 21 the group would have to be nonabelian. These are necessary alternatives only. In particular the orbit of the vector $B$ there gives a code of at most 21 words with pairwise Hamming distances at least 102.

Use the prime-order table and the unique extension in that proof. The kernel $K$ on the erased quartet has index 1 or 3, since the group has odd order. All elements of order three move three erased labels, so $3\nmid |K|$. Every nontrivial 7-subgroup acts freely on the 2,968 rows by the absence of fixed rows for elements of order seven. Its order therefore divides seven.

Let $P$ be a nontrivial 5-subgroup. It fixes at least the four erased branches individually, and the total number of fixed branches is $57\bmod5$. Hence it fixes at least seven, exactly the seven fixed by any order-five element in $P$. Every other branch has trivial stabilizer in $P$, so $|P|$ divides 50 and is at most 25. On each fixed branch the 56 slots include a common fixed slot since $56\equiv1\bmod5$. The direct route and five fixed intermediates produce the full set of six common fixed slots in any other fixed branch. Thus $P$ fixes pointwise a single 50-vertex degree-seven graph $F$, and acts freely elsewhere on the full graph.

## Excluding both groups of order 25

Suppose $|P|=25$. Let $C_f$ consist of the fifty neighbors outside $F$ of $f\in F$. The $C_f$ are pairwise disjoint by uniqueness of the common neighbor of any two nonadjacent vertices of $F$. Put
$$
 Z=V\setminus\left(F\cup \bigcup_{f\in F} C_f\right).
$$
There are $3250-50-50\cdot50=700$ vertices in $Z$, forming 28 free orbits. Every $x\in Z$ has one neighbor in each $C_f$, the unique common neighbor with $f$, so seven neighbors remain in $Z$. This is the [Hoffman–Singleton orbit construction](../moore_star_vs_hoffman_singleton_20261124/README.md#the-order-five-continuation-paired-matchings-must-form-alternating-rings) with the entire group acting.

Fix an orbit $U\subset Z$ and $x\in U$. For every other $y=gx\in U$, the two neighbors of $x,y$ in each $C_f$ are distinct because $g$ acts freely there. Thus all routes from $x$ to the other 24 members of $U$ must stay in $Z$. Write $a_W$ for the number of neighbors of $x$ in orbit $W\subset Z$. Since all orbits have size 25, a vertex of $W$ has exactly $a_W$ neighbors in $U$. Hence
$$
              \sum_W a_W=7,\qquad
              a_U+\sum_W a_W(a_W-1)=24.
$$
The within-orbit degree $a_U$ is even. The regular action makes the induced graph on $U$ a Cayley graph of the abelian group $P$, forcing $a_U\le2$. Two steps $g,h$ distinct up to inversion give the square $x,gx,ghx,hx$. If $a_U=0$ then a part of size at least six already contributes at least 30. Otherwise convexity gives a maximum of $5\cdot4+2\cdot1=22$. Thus **all 28 orbits have internal degree two**. In fact the remaining five contacts must all go to one other orbit.

For $g\ne1$ write $b_g$ for the number of full vertices adjacent to their images. Such vertices lie in $Z$, since a common fixed neighbor would make a triangle. Each of the two within-orbit neighbors of every $x\in Z$ is reached by exactly one group element. Thus
$$
                     \sum_{g\ne1} b_g=700\cdot2=1400.
$$
On the other hand the projector $(400I+50D-J)/750$ onto the 7-eigenspace of full adjacency $D$ gives
$$
                \operatorname{tr}(g|_{E_7})=\frac{335+b_g}{15}
$$
because $g$ fixes exactly 50 vertices. The trace is an integer, being rational and a sum of roots of unity. Hence $b_g\equiv1\bmod3$ for each $g\ne1$. Their sum would be zero modulo three, whereas $1400\equiv2\bmod3$. This excludes order 25.

## Combining the primes

Now $|K|\mid35$. If both primes occur their Sylow subgroups are normal and commute. But an element of order seven would then preserve the eighteen fixed rows of an element of order five, contradicting freeness. An element of order three cannot commute with one of order seven, by the same argument using four fixed rows.

Nor can elements of orders three and five commute. The latter would fix all four rows fixed by the former, while the former's action on the latter's eighteen fixed rows requires the intersection size to be a multiple of three. When $K$ has order five, any order-three element would act trivially on $K$ since its automorphism group has order four. This completes the stated restriction.
