# Where the exceptional adjacent powers occur as an orbit

Use the canonical ABC row and count its complete CA and B tiles by the column (u,v). With no unmatched C, one refinement applies Q(u,v)=(u+v,u). The unmatched cell contributes a separate term as in the [color recurrence](COLORS.md). On the finite vector spaces below, apply Q as an operator on *all* tile counts modulo p. The table describes its actual orbits, including the zero vector.

| p | Orbit sizes of Q on two coordinates modulo p | Mechanism |
|---:|---|---|
| 2 | 1, 3 | Multiplication by a generator of the three nonzero elements of the quadratic field |
| 3 | 1, 8 | Multiplication by a generator of the eight nonzero elements of the quadratic field |
| 5 | 1, 4, 20 | Four nonzero vectors on the repeated eigenline, twenty off it |
| 7 | 1, 16, 16, 16 | Three multiplicative cosets in the quadratic field |

**PROVED.** The characteristic polynomial X²−X−1 is irreducible modulo 2,3,7. Thus Q acts as multiplication by one root λ in the field with p² elements. At 2 its order is 3. At 3 and 7 one has λ^(p+1)=−1 by the norm, so its order is 2(p+1), since p+1 is a power of two. All nonzero orbits have that length. At 3 the entire nine-point space consists of the fixed zero and a single eight-cycle. This gives **3²−2³=1 as an orbit decomposition of the same refinement that produced the traces 3 and 7**. The theorem on uniqueness of consecutive positive perfect powers supplies a separate global arithmetic statement. [Mihăilescu](https://doi.org/10.1515/crll.2004.048)

## The two different groups of order twenty

At 5 set X=3v and Y=u−3v. Direct substitution gives (X,Y)↦3(X+Y,Y). On Y=0 the four nonzero possibilities form one orbit. On Y≠0 set x=X/Y, h=Y. The action becomes
\[
 (x,h)\longmapsto(x+1,3h).
\]
The two cycles have relatively prime lengths five and four, proving the twenty-cycle. Forgetting h leaves the translation x↦x+1 on the five root labels. A choice of starting root and generator identifies the labels with those of the golden quintic.

The twenty-cycle on lifted vectors is cyclic. The quintic Galois group of order twenty instead acts on the twenty pointed tournaments in [the packet](PACKET.md); its elements have orders 1,2,4,5. Both objects sit in one explicit system. The 80 invertible upper triangular matrices on (X,Y) can be written uniquely as
\[
 h_0\begin{pmatrix}a&b\\0&1\end{pmatrix},\qquad h_0,a\in\mathbb F_5^\times,\quad b\in\mathbb F_5.
\]
On a movable projective root x, scalar lift h, and choice γ of one of its four tournament orientations, their action is
\[
 (x,h,\gamma)\longmapsto(ax+b,\ h_0h,\ a\gamma).
\]
Here one orientation has been chosen to label the four orientations by the four slopes. This action on 80 triples is simply transitive. Forget h to obtain the 20 pointed tournaments; forget γ to obtain the 20 non-eigenvectors; forget both to obtain the five roots. In these coordinates the single refinement Q advances x and h and leaves γ fixed. Frobenius acts through the affine factor after choosing the lift h₀=1. This identifies exactly which coordinates must be retained when comparing the two orders of twenty.

## Evaluating an integer

The program `python3 evaluate.py 8 9 15 112 113` evaluates four operations for each requested integer. It returns the canonical ABC prefix populations and root direction, the Dickson exponent's effect on labels j↦nj, the number of integral ideals of norm n in the quintic field, and the state of the seven-site prime tape through n. The first and last are prefix computations over respectively cells and primes. The norm coefficient is multiplicative on coprime inputs and counts actual ideals. The label multiplication refers to transport between the radical root sets at the two trace parameters. It need not be a Galois automorphism of the original field. At multiples of five it can collapse the labels. The fixed projective point ∞ and the zero tile vector are displayed separately. Prime labels and the ray color decide information that an ABC prefix or a bare tournament cannot supply.

Run `python3 evaluate.py --check` for an independent check of the physical orbits, the 80-element group action, integer norm coefficients, and small positive and adverse prime cases. The arithmetic prime update uses the same Fibonacci matrix as the prefix recursion. If p≡1 (mod 5), set k=(p−1)/5: the five roots are fixed exactly when Fₖ≡0 (mod p), equivalently when Qᵏ is scalar. Otherwise a nonzero translation cycles them all. Indeed φ lies in the residue field, k is even, and Binet's identity makes this test equivalent to (φ²)ᵏ=1. For p≠1 (mod 5) the good Frobenius has one fixed root. The executable computes Fibonacci pairs by fast doubling and compares with literal root counts at every good prime below 5,000. This criterion was recovered independently by a concurrent session. [Fibonacci splitting test and ray coordinates](../golden_colors_quintic_euler_20261203/PRIME_PHASE.md)
