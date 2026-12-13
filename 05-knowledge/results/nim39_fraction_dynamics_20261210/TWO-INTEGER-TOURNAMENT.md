# Two integers recover a cyclic tournament with ultrametric triangle counts

**PROVED.** Within the class of translation-invariant tournaments on an odd cyclic group whose arc-triangle counts form an ultrametric, the two integers
$$
 (n,D)=(\text{number of vertices},\text{number of induced diamonds})
$$
determine the entire tournament up to isomorphism. A diamond consists of a directed triangle and a fourth vertex beating or losing to all three. The decoder recovers the ordered list of prime factors and terminates after one division for each factor. A 147-vertex pair below shows the failure of even the *full skew spectrum* when the common cyclic construction is relaxed to allow different subtrees at the same level.

### A decoding formula at every size

Let $S$ be the skew adjacency matrix with entries $0,\pm1$. Put $A=\operatorname{tr}(S^4)/n$. This is available from the two given integers:
$$
 nA=2\binom n2^2-4\binom n4-32D.
$$
Indeed the first two coefficients in the polynomial of the squared skew frequencies are $\binom n2$ and $\binom n4+8D$. Taking the second power sum proves the identity. [Four-vertex determinants and the Weierstrass skew cubic](SKEW-TOPOLOGY-CUBIC.md)

The [cyclic ultrametric classification](TRIANGLE-METRICS.md) supplies a tower of Paley tournaments of prime sizes $p_1,\ldots,p_k$, each $3\pmod4$. At each level the internal tournaments are isomorphic. Reversing any one whole quotient leaves its abstract type unchanged. Let the top quotient have order $p$, the common child order be $h=n/p$, and the child statistic be $A_h$. Then
$$
 A=p(p-1)h^3+A_h. \tag{1}
$$
In fact the skew matrix of the lexicographic product is $S_p\otimes J_h+I_p\otimes S_h$. On the subspace of block-constant vectors its nonzero squared frequencies all equal $p h^2$, with $p-1$ eigenvectors counting both signs. On the orthogonal complement there are $p$ copies of the child spectrum without its constant vector. Summing fourth powers and dividing by $n$ gives (1). The same argument works at any arity with a doubly regular quotient.

**Decoder.** For $n>1$ take
$$
              p=\left\lfloor\frac{n^3}{A}\right\rfloor-1,
       \qquad (n,A)\longleftarrow(n/p,\ A-p(p-1)(n/p)^3),
$$
and repeat until $n=1$. To prove that rounding is safe, write $x=A/n^3$, with $x=0$ at a singleton. Equation (1) gives $x=(p-1)/p^2+x_h/p^3$. Induction gives $0\le x<1/4$, since $p(p-2)^2>1$ for every $p\ge3$. More sharply, for a nonsingleton,
$$
              \frac{1}{p+2}<\frac{p-1}{p^2}\le x
                     <\frac{p-1}{p^2}+\frac1{4p^3}<\frac1{p+1}.
$$
Taking reciprocals proves the decoder. Thus even the *linear* coefficient of the [skew Weierstrass cubic](SKEW-TOPOLOGY-CUBIC.md), together with order when $n\ge6$, suffices on this family. Global negation and independent level signs remain invisible on a fixed labeled group; they give isomorphic tournaments.

For example the two orders of the factors of 21 produce different trees already at their first partition.

| Outer and inner arities | $A$ | Diamonds | Least odd elliptic pole |
|---|---:|---:|---:|
| $3,7$ | 2,100 | 630 | 15 |
| $7,3$ | 1,140 | 1,260 | 13 |

Both have 385 directed triangles and the same score cubic $y^2=x^3$. The independent geometric measurement in the last column is the least pole order on a fixed smooth real curve realizing the cyclic orientation. It too determines the top arity. Reapplying it on the recovered child subgroup determines the rest. [Pole reconstruction theorem](ELLIPTIC-MOORE-COVERS.md#one-arc-measures-the-least-pole-order-of-the-whole-odd-function)

### What interchanging two levels costs

Let adjacent factors $p<q$ have a common suffix of order $h$. In the tower statistic $A$, putting $p,q$ in that order exceeds the result in order $q,p$ by exactly
$$
        h^3(q-p)(p-1)(q-1)(pq-1).
$$
Subtract (1) twice. All suffix terms cancel; the preceding terms in (1) see the same suffix size and cancel as well. Consequently sorting the primes increasingly minimizes the diamond count, and sorting decreasingly maximizes it. The difference in diamond counts is the displayed quantity times $n/32$, with the opposite sign. For arbitrary distinct ordered lists of the same prime multiset the lexicographically smaller list has fewer diamonds: at the first difference the bounds for $x$ separate the possible tails.

### A pair that defeats spectral reconstruction

Even switching one vertex of any nontrivial regular tournament preserves $D$ and changes its degree sequence. There are stronger failures *among regular ultrametric tournaments*. Let $U,V$ be the two 21-vertex towers in the table. In the Paley tournament on $\mathbb F_7$ with positive steps $1,2,4$, replace three vertices by $U$ and the other four by $V$. In one case choose $0,1,2$ for the $U$ blocks; in the other choose $0,1,3$. The first triple is transitive and the second cyclic.

All cross-block arc-triangle counts are 42 (each base arc has two cyclic completions and each completing block has 21 members). The counts inside the blocks are at most ten. The top partition is therefore intrinsic to the metric. Its three blocks of type $U$ are distinguishable from type $V$ by their internal diamond counts. An isomorphism would have to take a transitive triple in the quotient to a cyclic triple, which is impossible. Both 147-vertex examples are nevertheless regular, have ultrametric triangle counts, and have identical full skew characteristic polynomials. The block-constant spectrum is that of $21S_7$; the other eigenvalues are the combined internal spectra of three $U$'s and four $V$'s with their constant vectors removed. It does not matter where these seven spectra were placed. The differing placements also show that the two examples have different *orientations* even though the ordinary, unoriented metric spaces are isometric (the top balls may be permuted arbitrarily by the metric).

**FINITE-EXACT checks.** Run `python3 -B tournament_diamond_decoder.py` in this folder. It counts the diamonds directly in both 21-vertex cases, checks the two 147-vertex metrics and trace sums, and round-trips ordered prime tuples with at most six factors from $3,7,11,19$ through the two-integer decoder.
