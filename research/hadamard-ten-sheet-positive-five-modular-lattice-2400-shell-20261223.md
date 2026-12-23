# The same ten-sheet transport gives a rank-16 even 5-modular lattice, minimum six and 2400 shortest vectors

Continue the [E8 Fano ten-bank with 2.A10 stabilizer](hadamard-fano-ten-bank-E8-height-three-spin-A10-20261223.md). The simplex center gives a positive metric preserved by ALL the actual integral name lifts. In this single rank-16 lattice both the fifth-prime determinant and the 24-cell-derived 2400 shell are exact.

Let L=D8^+ be the E8 lattice in the explicit octonion frame, with seven integral orthogonal slopes U_i=(I+L_(v_i))/2. The nine finite slopes form a regular simplex of unit edges. Its centroid is
 mu=(I+sum U_i)/9=(3I+sum_(j=1)^7 L_(e_j))/6,
since each Fano point lies on three lines. Put B=3mu=(3I+sum L_(e_j))/2. In the explicit integral E8 basis of the preceding note, B is integral (equivalently the sum I+sum U_i is divisible by3 as a matrix). It has B^T B=BB^T=4I by the paravector norm. Define on L⊕L the symmetric form
 Q(u,v)=3(||u||²+||v||²)−2<B u,v>.
The form is integral and even because L is even unimodular and B preserves L. Its eigenvalues relative to the ordinary product form are 1 and5, each eight times. It is positive, with determinant 5^8.

## 1. Exact modularity and the shared name group

With ordinary unimodular inner product on L⊕L, the form matrix is
 M=[[3I,−B^T], [−B,3I]].
Its inverse is (1/5)[[3I,B^T],[B,3I]]. The adjoint B^T is integral on L by unimodularity. The sign change J=diag(I,−I) conjugates M to 5M^-1. The dual lattice for Q identifies via M with the original module carrying M^-1, so the identity proves 5-modularity: the norm form of the dual, multiplied by five, is isometric to Q. Equivalently 5Q-dual has the corresponding integral scaling. No use of lattice classification is required.

All ten-bank name lifts preserve Q. First note mu^T mu=(4/9)I and
 Q=3||v−mu u||²+(5/3)||u||².
Every affine composition of two finite simplex reflections fixes the centroid mu. It is x→A x C+D with A,C orthogonal, so its lifted ambient action (u,v)→(C^-1 u,A v+D C^-1 u) preserves both norms in the last display. The remaining generator is (u,v)→(w^-1 v,−w u) for a difference w=a−b of two nonzero finite vertices. Their equal distance to zero and centroid implies <w,mu>=0, hence the linear reflection r_w(mu)=mu. In paravector matrices this says w mu^T w=−mu. Substitution into Q shows that its cross term is unchanged under the swap, as are the two diagonal terms. Consequently the entire nonsplit 2.A10 group of order10! acts by isometries of this actual rank-16 even lattice.

## 2. Exact minimum and kissing count

The lower spectral bound gives Q(u,v)>=||u||²+||v||² with equality only if v=B u/2. If exactly one entry is nonzero, Q>=6, and equality gives any of the 240 E8 roots. If both are nonzero, the only possible norm below six is four (evenness); it requires both u,v roots and v=B u/2. None of the 240 roots u has B u/2 another root, as the following exact shell computation certifies. Thus minimum is six.

For Q=6 with both u,v nonzero, the pair of ordinary squared norms can only be (2,2),(2,4),(4,2). In the unequal cases equality in the spectral lower bound would force equal norms, impossible. In the root-root case Q=6 is exactly <B u,v>=3. Enumerate the E8 roots as the 112 vectors ±e_i±e_j (i<j) and the 128 half-sign vectors with an even number of negative signs. The exact mixed inner-product histogram over all 240² ordered pairs is
{"hist":{"0":13440,"1":13440,"2":6720,"3":1920,"-1":13440,"-3":1920,"-2":6720},"counts":{"8":240}}
In particular inner product 4 never occurs, and each root u has exactly eight v at inner product3. Therefore the norm-six shell has 2*240+240*8=2400 vectors exactly.

Reproducible integer replay (x,y are doubled root coordinates, Fano basis matches Cayley-Dickson convention):
```
roots = all doubled integer roots with two entries ±2
      + all 8-sign vectors with even negative sign count
W=(3,1,1,1,1,1,1,1)
for x,y in roots × roots:
    record dot(octonion_mul(W,x),y)/8
```
The octonion product is exact integer arithmetic. The absence of inner product4 is equivalent to absence of root B u/2. No approximate sphere enumeration or unproved norm upper bound involved.

## 3. Dictionary

This obtains E8, an even determinant-5^8 rank-16 lattice of minimum6, an order-10! spin symmetry group, and a 2400 shortest-vector shell from the SAME named ten sheets. It connects the E8 Fano incidence proof, the prior [Hurwitz 24-cell vs S4 stabilizer](hadamard-hurwitz-five-sheet-stabilizer-binary-icosahedral-equal-sign-1440-20261223.md), and [scalar quaternion Schur filter](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/research/scalar-quaternion-odd-central-factor-schur-filter.md), with a genuine positive metric, not a numerical analogy. In particular the prime-five determinant arises from the center of the regular nine-vertex simplex and its shared transport; it is not substituted independently at each prime. This note does not claim novelty relative to the known classification of modular lattices, nor a general arithmetic intersection-positivity theorem.
