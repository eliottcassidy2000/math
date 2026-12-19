# Two corner clocks on a doubly regular tournament

The [distance-regular corner-clock calculation](https://github.com/eliottcassidy2000/math/blob/e1dd876265edca4381d7b11992e05183d0fa8851/research/moonshine-distance-regular-corner-clock-complete-smith-spectrum.md)
uses a symmetric transfer, so the corner Hankel and the forward-walk Gram
read are the same. A doubly regular tournament separates the two
integrally. Background: [Reid–Brown](https://doi.org/10.1016/0097-3165(72)90098-2)
and [Jørgensen, Normally Regular Digraphs](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v22i4p21/pdf).

Take n=4t+3 and outdegree k=2t+1. Every pair shares t out-neighbors. In
a regular tournament, the adjacency A is normal because A+A^T=J-I and A
commutes with J. Thus it also has t common in-neighbors per pair.
For i→j, A²_ij=t follows by counting the out-neighbors of i other than j
which point to j: equivalently use the outdegree of j, its t common
out-neighbors with i, and its t common in-neighbors with i. More directly,
the k out-neighbors of i consist of j, those t common out-neighbors, and
the k-1-t=t middle vertices on an i→j two-step walk. If j→i the count
is k-t=t+1. Hence

    A² = t A + (t+1) A^T,       A²+A+(t+1)I=(t+1)J.

Multiplication by A-kI proves a monic integral recurrence of order three
for every clock. All higher rows and columns reduce by unimodular
operations to zeros beyond its first three.

For a vertex mark e, the directed return moments m_j=e^T A^j e satisfy
m_0=1, m_1=m_2=0, m_3=c=k(t+1), m_4=2tc. Thus the nontrivial 2x2 part
of the return Hankel is c times [[0,1],[1,2t]], a unimodular matrix.
The directed return Smith factors are (1,c,c).

The forward Gram clock instead pairs (A^i e)^T(A^j e). The three vectors
e, Ae, A^T e are mutually orthogonal and have squared lengths (1,k,k).
Replace A²e by A²e−tAe=(t+1)A^Te, an integral unimodular change in the
three forward columns. Its Smith factors are (1,k,k(t+1)²). Both clocks
have rank three over Q, and even have the same absolute determinant.
But they have different individual invariant factors: at every 2-power
the Gram clock's second factor is a unit, whereas the return clock
loses both nonconstant factors whenever t+1 is even.

At n=7 the lists are (1,6,6) and (1,3,12); at n=3 they coincide.
The nonunit 2-adic valuations at general n are (v,v) versus (0,2v),
where v=v2((n+1)/4). So looking only at the determinant overlooks an
exact difference between reversing the second leg and closing a
directed return. Checked the defining A² identity row-by-row and the
moments through fourth order at 646 marked Paley vertices, over 14
prime sizes from 3 through 103. This is a clock identity, not a
Hamilton-path count or a resolution of Chan–Pak.
