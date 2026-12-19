# A single lexicographic restriction test detects common splitting of three flags

For finite descending subspace flags A_a,B_b,C_c, write D_bc=B_(b+1)+(B_b ∩ C_c). This is a single lexicographic flag with B priority. Giving consecutive B steps a weight gap greater than the whole C range is the finite model of the source's [join-of-meets convolution](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M59505.lean#L65-L70): earlier B steps do not meet the cutoff, all later ones fill B_(b+1), and the b-th contributes B_b ∩ C_c.

**The three flags share an adapted basis if and only if restriction to every A_a commutes with this one lex compilation:**
```
A_a ∩ D_bc = (A_a ∩ B_(b+1)) + (A_a ∩ B_b ∩ C_c)    for all a,b,c.
```
The right side is always contained in the left. Hence a single sum of the nonnegative rank gaps, using any positive weights, certifies the condition. The left ranks are read from the composite pair (A,D) by [the finite pair decoder](./absolute-shtuka-finite-pair-grid-lexicographic-joint-reconstruction.md). The right ranks use the ordinary two-space sum formula: dim(A_a∩B_(b+1)) + dim(A_a∩B_b∩C_c) − dim(A_a∩B_(b+1)∩C_c). The two triple intersection terms are actual geometric reads, not inferred from the original pair laws.

## Proof

Necessity is distributivity of coordinate subspaces. For sufficiency take π_b:B_b→B_b/B_(b+1). The images π_b(A_a ∩ B_b) and π_b(C_c ∩ B_b) are two flags on this quotient. Their intersection is π_b(A_a ∩ D_bc): a vector in A_a∩B_b representing an element of the second image differs from a representative in C_c∩B_b by an element of B_(b+1). The test makes this equal to π_b(A_a ∩ B_b ∩ C_c). Choose a basis adapted to the two image flags (in their grid of intersections, choose complements to the sums of the next two intersections; block dimensions telescope). Lift each basis vector inside the simultaneous A and C steps of its deepest memberships, which the image equality permits.

Repeating over b gives a basis of V adapted to B. For each A_a, the named lifts belonging to its levels form an independent set of size Σ_b dim π_b(A_a∩B_b)=dim A_a, so they span it. The same argument spans every C_c. No second lex order is required.

## Smallest hidden circuit

In three-dimensional space the high lines through e_1+e_2, e_1, e_2 have the same pair and triple intersection table as three independent lines. The numerical law has three singleton atoms and no negative atoms. Yet at the B cut immediately below the B high line, using the C high line gives D=B+C. The left rank is one whereas the two right summands vanish. This is the smallest circuit instance of the [binary link-sum obstruction](./absolute-shtuka-binary-filtration-link-sum-certificate.md). An exhaustive F2 check for binary flags gave agreement with explicit basis search for all 8, 125 and 4,096 ordered triples of subspaces in dimensions 1, 2 and 3.

This is an exact comparison of finite flags over a field. It does not show that the source's special geometric objects pass this test or that a common field basis has a marked integral lift.
