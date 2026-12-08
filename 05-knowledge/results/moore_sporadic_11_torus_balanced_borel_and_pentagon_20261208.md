# The same 11, three different carriers: Moore charts, sporadic symmetry, and balanced Borels

This extends the [Ogg prime-support sieve](petersen_f4_triality_ogg_torsion_simple_group_alphabets_20261208.md), [level-11 prime clock](three_prime_clocks_23_89_3851_pythagorean_fold_20261208.md), [Petersen edge maps](three_to_five_duality_berggren_platonic_petersen_faces_20261208.md), and the [balanced divisor-packet work](four_against_one_cubic_aliquot_200_20261208.md).

## A real hierarchy of rearrangements: 6, 126, 352

[Hafner's construction and chart counts](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v11i1r77) give three actual choices of decomposition, counted as stabilizer indices:
\[
\begin{array}{c|l|r|r}
\text{graph}&\text{chosen description}&\text{full automorphism order}&\text{descriptions}\\\hline
\text{Petersen}&\text{two opposite pentagons}&120&6\\
\text{Hoffman--Singleton}&\text{points and lines of a biaffine plane}&252000&126\\
\text{Higman--Sims}&\text{two induced Hoffman--Singleton graphs}&88704000&352
\end{array}
\]
The chart stabilizer orders are \(20,2000,252000\). The first row is the six cyclic labels in the Petersen work. The Hoffman–Singleton frame index \(126=3^2\cdot2\cdot7\) is literally an \(F=U+S\) packet: of the nontrivial proper divisors there are \(F=10\), \(U=3\) prime ones, and \(S=7\) squarefree ones, with overlap. The next index is \(352=2^5\cdot11\), no longer balanced.

An order-11 automorphism of the Higman–Sims graph acts freely on its 352 decompositions: it cannot interchange the two halves with odd order, and an invariant half would have an order dividing 11 automorphism of a Hoffman–Singleton graph whose full group order has no factor 11. Thus both restrictions would be trivial. The action consists of exactly **32 cycles of eleven decompositions**. The sporadic enlargement gains a new operation moving between the Moore descriptions, not an 11-symmetry inside the Moore piece. Equally, since 7 does not divide the biaffine chart stabilizer order 2000, an order-seven Hoffman–Singleton automorphism acts in 18 cycles on its 126 charts. These are statements about actual sets of descriptions, not just factorization of graph sizes.

## The order-11 torus and the exact balanced Borel condition

For \(\mathrm{PSL}_2(q)\) the point stabilizer in its natural projective-line action has order \(N=q(q-1)/\gcd(2,q-1)\), the unipotent part times the split torus. In the archive convention \(F,U,S\) count the nontrivial proper, prime proper, and squarefree proper divisors, respectively. For composite \(N\) with \(k\) distinct primes:
- if squarefree, \(F=S\) and \(U=k>0\);
- otherwise \(S=2^k-1\), \(U=k\), and balance asks \(\tau(N)=2^k+k+1\).
For \(k=1\) this gives \(p^3\); for \(k=2\) it would require 7 divisors, impossible; for \(k=3\) it gives \(p^2qr\) with distinct primes. For \(k\ge4\), even the minimum non-squarefree divisor count \(3\cdot2^{k-1}\) exceeds \(2^k+k+1\). Prime inputs are the vacuous third family.

For the Borel of a simple \(\mathrm{PSL}_2(q)\), this yields a sharp classification. If \(q=\ell^f\) is odd, \(\ell^f\) is the entire defining-prime factor of \(N\). The cube case would require \((q-1)/2=1\), impossible for a simple case. If \(f=2\), \((q-1)/2\) is a multiple of 4, not a product of two distinct primes. Therefore balance occurs exactly for **prime** \(q\) with \((q-1)/2=a^2b\) for distinct primes \(a,b\). For even \(q=2^f\), \(f\ge3\) rules out the mixed packet and \(q=4\) does not supply its two odd factors. No even-field simple \(\mathrm{PSL}_2(q)\) Borel is balanced.

In the order-11 torus slice, \(q\equiv1\bmod22\), so the balanced fields are precisely the primes among \(22a^2+1\) or \(242b+1\) with the variable a prime different from 11. The first is 89, obtained with \(a=2\). At 23 the Borel has order \(23\cdot11\), squarefree; at 89 it is the actual group \(89:(4\cdot11)\) of order \(2^2\cdot11\cdot89\), balanced. The plausible matching packet \(2^2\cdot11\cdot23\) divides the full group order at 23 but cannot be a subgroup: index six would give an injection of the simple group (order 6072) into \(S_6\), impossible. This is an actual arrangement obstruction behind a divisor coincidence.

## Elliptic Frobenius does not read this balance bit

On the level-11 curve \(y^2+y=x^3-x^2\) (11.a3), enumerate \(q+1+\sum_x\left(\frac{1+4x^2(x-1)}q\right)\) points. All the fields below are \(1\bmod22\), so all four group tori have a local 11 and all four elliptic Frobenius determinants mod 11 are 1.

| \(q\) | Split torus order | \(\#E(\mathbb F_q)\) | Frobenius on \(E[11]\) | Borel balanced? |
|---:|---:|---:|---|:---:|
| 23 | 11 | 25 | irreducible \(X^2+X+1\), order 3 | no |
| 67 | 33 | 75 | split \((X-7)(X-8)\), order 10 | no |
| 89 | 44 | 75 | split \((X-7)(X-8)\), order 10 | yes |
| 199 | 99 | 200 | irreducible \(X^2+1\), order 4 | yes |

Thus splitness and balance are independent on this finite exact square. The strongest witness is 67 versus 89: **the whole geometric 11-torsion action is conjugate**, but the actual split Borel changes its divisor type. From these matrices at 23 and 89 the actions on the twelve lines of \(E[11]\) are respectively four triples and two fixed lines plus two pentagons. This projective line is an elliptic torsion object, not the split torus in \(\mathrm{PSL}_2(q)\).

## Conditional Moore order-11 pencil: 25 rows, 270 columns, rank 21

Suppose a degree-57 Moore graph exists, and \(g\) is an order-11 automorphism. Its number of fixed vertices is \(5\bmod11\). The fixed induced graph has girth at least five and every nonadjacent pair has a unique common fixed neighbor. Its minimum degree is at least two (the degree at a fixed vertex is \(57\bmod11\)). In a graph with these properties it is regular: write \(A^2+A=J+\mathrm{diag}(d_i-1)\), commute with \(A\), and get \(d_i=d_j\) for every nonadjacent pair. The complement is connected, since a nontrivial join between two sets of size at least two would create a 4-cycle, and a universal vertex gives a star by triangle-freeness. By [Hoffman–Singleton's degree list](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) the regular fixed degree is 2 or 57. The latter would make the whole connected graph fixed, so the fixed graph is exactly a pentagon. This uses the same standard fixed-point method as [Mačaj–Širáň](https://doi.org/10.1016/j.laa.2009.07.018).

The 295 free orbits separate into 25 shell orbits (five around each fixed vertex, each of whose 55 outside neighbors belongs to just that fixed vertex) and 270 remote orbits. Write the five shell groups around the fixed pentagon:
- Groups at adjacent pentagon vertices have no mutual shell edges, by girth five. Groups at distance two have a perfect matching of their five orbit slots: every shell vertex has a unique common neighbor with the other group's fixed vertex. Each matching of orbits lifts to a matching of vertices.
- Every remote orbit selects one orbit slot from each of the five shell groups. This follows from unique common neighbors with each fixed vertex. Each slot is selected by 54 remote orbits, since its other neighbors are the fixed vertex and the two shell matchings.
- Make the 25-by-270 binary matrix \(N\) of these selections. In a pair of distinct shell groups, a pair of slots has 11 common selections except for five deficit pairs where it has 10. To see it, fix a vertex in the first slot and count its common neighbors with the eleven vertices of the second; deduct the direct match if the groups touch in the shell cycle, or the unique two-link shell route if not. Each deficiency is a perfect matching of the pair of groups. Same-group slots have disjoint sets of selections.

Writing \(D\) for the five diagonal blocks \(J_5\), and \(P\) for the graph of the ten deficit matchings, the exact identity is
\[
 NN^\top=54I+11(J-D)-P.
\]
On group-constant vectors this is \(54J_5\) in group coordinates. On the 20-dimensional group-sum-zero space it is \(54I-P\), invertible because \(P\) is 4-regular. Thus \(\operatorname{rank}N=21\). The proposed five missing columns to complete it to strength-two index-11 uniform pair counts exist **iff the product of the five shell matchings around the shell cycle is identity**: a new column must be a deficit clique, equivalently a fixed point of that product, and all five starting slots must be covered. This is a precise five-step return obstruction/selector in the conditional quotient, not a proof that the Moore graph exists or that the return must close.

Neither \(\mathrm{PSL}_2(23)\) nor \(\mathrm{PSL}_2(89)\) can act faithfully on such a graph. At prime 23 a fixed subgraph must be nonempty because \(23\nmid3250\), and each fixed degree is \(11\bmod23\). The same fixed-graph argument and the degree list force 57, i.e. the whole graph. At 89 a fixed vertex's 57 neighbors have to be individually fixed (\(89>57\)), and this propagates. In both cases, Cauchy excludes the whole simple group, whose order contains its defining prime, even though its order-11 torus alone has not been excluded. This separates the local clock from a possible global completion.
