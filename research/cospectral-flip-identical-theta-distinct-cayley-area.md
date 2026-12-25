# Two same-founder cospectral triangle flips with identical theta changes and different transported areas

This answers the question in [the Cayley triangle-flip note](https://github.com/eliottcassidy2000/each-problem/commit/77de4c05ac1b8823f825a23c6926de779fb99430). The founder is one regular nine-vertex tournament. Its outgoing row masks, with vertex labels 0 through 8 and bit j indicating the arc i to j, are

    116 201 170 449 78 282 420 305 23

Mark either P=(1,2,6) or Q=(1,4,7), and reverse exactly the three arcs of the chosen directed triangle. Write A for the founder's skew adjacency with signs +/-1 off diagonal, and A_P, A_Q for the two outcomes.

## Exact verification

All three boards are regular, so every named score stays at four. For each of the three matrices the even trace data (k=2,4,6,8) are (-72,1064,-17448,301384); e.g. these may be checked as signed squared Frobenius norms of its first four powers. By skew-symmetry the odd coefficients are fixed, and Newton's identities give the same characteristic polynomial x^9+36x^7+382x^5+1108x^3+9x. Both flips have the *same nonzero* ordered pair of theta changes (Delta J, Delta C)=(256,768), with J=sum_ij A_ij(A^2)_ij(A^3)_ij and C=sum_ij ((A^2)_ij)^3 in the [named theta ledger](https://github.com/eliottcassidy2000/each-problem/commit/1fbb8779fd7636565e239ab775ac51a47d870d58). These identities can be checked directly using the displayed row masks.

At Cayley scale t=1 put M=I-A^2. For either marked triangle (i,j,k), write U=[e_i-e_k,e_j-e_k]. The squared transported area is det(U^T M^(-1) U). The bordered matrix [[M,U],[-U^T,0]] has determinant det(M) times this squared area, by the Schur complement. Direct integer elimination gives det(M)=1536^2 for the common founder, and the bordered determinants are respectively 442368 and 327680 for P and Q. Thus the two squared areas are respectively 3/16 and 5/36. Under either cospectral flip the squared area of its own marked triangle does not change by the cited transport identity. With flip strength |beta|=2 in this basis, the two Cayley chord distances are respectively sqrt(3) and 2sqrt(5)/3.

The two flips are in the same founder, have the same full spectrum, preserve the same entire named score vector, and make exactly the same changes in each theta scalar. Yet their transported area distinguishes them. This does not assert their entire named pairwise ledgers agree.

## Reproducible arithmetic

For each row mask m_i set A_ii=0 and A_ij=2*((m_i>>j)&1)-1 otherwise. For each chosen triple check that A_ij=A_jk=A_ki, then negate those three skew pairs. Compute squares and cubes by ordinary integer matrix multiplication, form the displayed sums, and use exact fraction-free elimination on the two 11-by-11 bordered matrices. The calculation requires no enumeration or numerical spectral matching.
