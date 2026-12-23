# Four marked transverse sheets: the cross-ratio centralizer gives a sharp completion capacity

Follow Cauchy's [three-subspace passport](https://github.com/eliottcassidy2000/math/commit/a9022ab13772396d6a6122f4339c1e08b3e89b55) one rung farther. Restrict to the fully mixed case where each subspace is dimension n in V=F_q^(2n) and every two are complementary. Every triple has identical named rank data, but the fourth has a genuine hidden matrix. Retaining THAT marked matrix yields an exact higher-order capacity, and distinguishes the split and Jordan cases.

## 1. Four sheets store a matrix, not a further dimension

Fix the first three as infinity=0⊕W, zero=W⊕0, one=graph(I), W=F_q^n. Every remaining sheet is graph(X); two graphs are complementary iff X−Y is invertible. Thus the fourth graph(M) is valid exactly when M and M−I are invertible. The stabilizer of the initial three sheets is diag(P,P), P in GL(W), so the marked fourth sheets are classified by similarity of M. Dimensions of all sums/intersections of subfamilies are identical; the rational canonical form is the information the triple passport loses. This is a precise analogue of the fourth mixed-operation register in the older tetrahedron discussion.

Write the F_q[x]-module W (x acts as M) as
 W=⊕_f ⊕_{l≥1} (F_q[x]/f^l)^{r_(f,l)},
where the irreducible f have degree d_f, excluding x and x−1. Put K=min_{r_(f,l)>0} q^(d_f r_(f,l)).

**Theorem.** Among simultaneous pairwise complementary extensions containing the four named sheets, with all finite graph matrices commuting with the marked M, the maximum number of sheets is exactly K+1. The maximum is attainable even if all finite graph matrices must commute pairwise. If matrices are required to lie in F_q[M] itself, the maximum is instead 1+min_f q^d_f. These are marked-compatible capacities, not bounds for arbitrary noncommuting partial spreads.

## 2. Exact reduction and lifting proof

The commuting algebra E=End_{F_q[x]}(W) has no maps between distinct primary factors. In each f-primary piece reduce a commuting map modulo f. A homomorphism from a length-l block to a longer length-m block has image divisible by f^(m−l), hence induces zero modulo f. Therefore ordered by block length, the mod-f matrix is block triangular. Its diagonal at length l is an arbitrary r_(f,l)-square matrix over K_f=F_q[x]/f. The map
 pi:E→∏_(f,l) Mat_(r_(f,l))(K_f)
onto these diagonal blocks is additive and multiplicative, because unequal-length cross terms vanish in a diagonal product mod f. It is surjective by taking block diagonal lifts. A map is invertible iff every diagonal block modulo f is invertible: block triangularity gives the iff on W/fW, and surjectivity on W/fW implies actual surjectivity by iterating W=T(W)+fW until f^L W=0. The finite source and target are equal size.

For a bank of matrices with unit pair differences, projections into every factor are injective. In an r-by-r matrix factor over Q=q^d elements, evaluation on ANY fixed nonzero vector is injective: a collision makes the difference singular. At most Q^r finite matrices are possible. The minimum over all factors gives an upper bound K, plus infinity.

For the converse, in each factor choose a field K_f^(r) of Q^r elements embedded as multiplication operators on itself (an r-dimensional K_f-space). This is a unit-difference bank. The projections of 0,I,M are multiplication by the three distinct base elements 0,1,x mod f. Choose K elements in every factor, include these three, and align the three named places across factors. Any remaining K−3 choices can be aligned arbitrarily. Lift to E as above, retaining the original 0,I,M; unit differences follow solely from the projections.

To obtain pairwise commuting lifts, on each length-l primary block choose the coefficient field K_f inside R=F_q[x]/f^l. It exists explicitly: lift roots of Y^Q−Y through powers of f, uniquely at each step since its derivative is −1; the roots are closed under addition/multiplication and give the coefficient field. Now take the field multiplication matrices over that subfield of R, separately on each equally long group of blocks. The lifts commute pairwise, and commute with M, which is scalar x in R. Retain M itself at its named slot, rather than replacing it by its coefficient-field residue. Its differences remain units regardless of the nilpotent part. This completes the construction with the exact original mark.

In the narrower algebra F_q[M] ≅ ∏_f F_q[x]/f^{L_f}, the same unit criterion and coefficient-field bank give 1+min_f q^d_f.

## 3. The cost of the forgotten mixed layer

Let
 D=Σ_f d_f Σ_(l,m) min(l,m) r_(f,l) r_(f,m),
 R=Σ_(f,l) d_f r_(f,l)^2.
The space of commuting homomorphisms has F_q-dimension D (each pair of cyclic blocks contributes d_f min(l,m)), while the diagonal quotient has dimension R. Every admissible ordered diagonal bank of size K, with the marked 0,I,M at the first three slots, has exactly q^((D−R)(K−3)) lifts to commuting-with-M banks. No further tests arise, since pair differences are units iff their shadow differences are units. This count does NOT impose pairwise commuting among the lifted matrices themselves. It measures the actual extra choices hidden by the projection.

The all-pairs restriction never sees these coordinates. The gluing requires the named fourth matrix and the Jordan lengths, not just its eigenvalues or characteristic polynomial.

## 4. Exact binary 3→5→9 and the first split/Jordan fork

Over F2 the only valid fourth marks at n=2 are the two order-three matrices: capacity five sheets. At n=3 every valid mark has irreducible cubic, capacity nine. At n=4:
| type | number of marked matrices | centralizer size | maximum sheets |
|---|---:|---:|---:|
| one irreducible quartic | 4032 | 16 | 17 |
| two length-one quadratic blocks | 112 | 256 | 17 |
| one length-two quadratic block | 1680 | 16 | 5 |

The last two have the same characteristic polynomial (x²+x+1)². The split case has r=2, d=2 and therefore capacity 17; its polynomial-only capacity is 5. The Jordan case has r=1, d=2, l=2 and capacity 5 even with the whole centralizer. This is the first binary coincidence of ordinary dimensions and characteristic polynomial with radically different compatible completion capacity.

Exact replay enumerated all 16,512,65,536 binary square matrices at n=2,3,4 respectively, checked invertibility of M and M−I, and counted valid fourth marks: 2,48,5824. Classified the quartic case by F=M²+M+I: F=0 (split), F≠0,F²=0 (Jordan), otherwise irreducible. Enumerated all commuting matrices for one representative of each type, then checked each attained bank pairwise for invertible difference AND commutation. Explicit rows-packed binary representatives and banks:
{"2":{"irreducible":{"count":2,"M":7,"centralizer":4,"maxSheets":5,"bank":[0,9,7,14]}},"3":{"irreducible":{"count":48,"M":94,"centralizer":8,"maxSheets":9,"bank":[0,273,94,426,187,229,335,500]}},"4":{"Jordan quadratic":{"count":1680,"M":4698,"centralizer":16,"maxSheets":5,"bank":[0,33825,4698,38523]},"irreducible quartic":{"count":4032,"M":4699,"centralizer":16,"maxSheets":17,"bank":[0,33825,9189,60406,63917,42948,51219,4699,24169,28631,55880,19506,12734,46495,38522,32140]},"split quadratic":{"count":112,"M":4713,"centralizer":256,"maxSheets":17,"bank":[0,33825,9654,46078,64940,41367,38472,20050,23611,14303,55322,4713,27620,61381,51827,31117]}}}
Bit convention: bit i*n+j is entry (i,j), zero-based row-major. Infinity is the extra nongraph sheet. These are finite checks of a general theorem, not evidence for an unrestricted Moore/Fermat/Chan–Pak proof.

## 5. Archive bridges

- [Three-subspace exact Grassmannian passport](https://github.com/eliottcassidy2000/math/commit/a9022ab13772396d6a6122f4339c1e08b3e89b55): all three-line planes are independent until the fourth sheet couples their address spaces.
- [27/125 affine lift and octahedral ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/27-125-affine-lift-and-octahedral-ports.md): the clock capacity uses block multiplicity times field degree, not merely ambient dimension. The binary 5,9,17 ladder looks like Chan–Pak's first sizes but is an independent complementary-subspace theorem.
- [64-tiling Sudoku shadow weighted gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md): keeping the common matrix-valued mark rather than the count is what distinguishes real overlap compatibility.
- [Mixed quadratic rank index](https://github.com/eliottcassidy2000/abstract-structures/commit/aa85add63c032ddd30bb681a479bebe623d47923): identical local dimensions can miss the joint rank. Here all triple portraits agree even at the maximum; the fourth chart detects the split/Jordan fork, and its centralizer counts the capacity exactly.
- [Balanced Fourier overlap lattice](https://github.com/eliottcassidy2000/math/commit/367a7644bc1ac3011f9877646a19e1575595d098): the residue-field test is performed in matched, named physical charts, not after independently changing all frames. This is the finite-field part of the user's marked integral gluing agenda; no cross-prime height bound follows automatically.

Next target: integral congruence lifts of the SAME commuting mark, for which reductions of integral centralizers may be proper subalgebras of the finite field centralizer. The split/Jordan fork shows exactly which information the comparison must retain.
