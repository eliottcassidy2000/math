# Upper central series and power kernel at the shortest tall endpoint

For e=3,T=4,p≥5, take the terminal group at rung seven and remove its two old complete companions, as in [the narrow/tall comparison](hadamard-aut-rung-seven-shortest-tall-versus-narrow-p-core.md). Let P be the largest normal p-subgroup of this relative endpoint. The known |P|=p²⁸ and class three do not specify the central filtration or whether its top order-p digits have p² lifts. In fact
```
|Z₁(P)|=p⁸, |Z₂(P)|=p¹⁸, |Z₃(P)|=p²⁸;
P^p=γ₃(P)=C_p²,   Φ(P)=γ₂(P),
dim P/Φ(P)=16.
```
The p-th power map is a homomorphism onto that two-dimensional final commutator space, with kernel of order p²⁶. Consequently the counts of elements of exact orders p and p² are respectively p²⁶−1 and p²⁸−p²⁶. The adjacent narrow endpoint e=T=3 has only elementary translations of dimension nine as its relative p-core.

## Proof

Use the linked presentation of the tall p-core as the product of the new three-dimensional affine translation group (B_0) and the residual p-core P₀. In P₀ the abelian normal layer is N=S⊕M⊕Y, where S=sl₃(k) (k=F_p) has upper, block-diagonal and lower spaces U,D,C of dimensions 2,4,2; M is the 9-dimensional three-column homogeneous affine module; Y is the 3-dimensional passive bank. The quotient is the two-dimensional lower translation and three-dimensional upper transfer space. Lifts F_v and E_c commute with one another; the F lifts in the p² chart have p-th power pU_v (identified with U_v in S), and E has exponent p. Mod N the two lifts therefore have independent elementary classes.

An element central modulo N cannot have a nonzero F component: commuting with a lower covector in S gives a nonzero block-diagonal component. If only its E component is nonzero, commuting with a bottom input in M gives a nonzero diagonal component through the transfer. These same tests rule out both components even for the second center, once the center in N is computed.

Inside N, the common F-fixed space in S is exactly U. Indeed commuting with every upper translation kills the lower covector and requires the diagonal two-by-two block to be scalar with the same scalar in the bottom entry. The traceless condition and p≥5 kill that scalar. The F-fixed part of M consists of its six upper coordinates, and the E transfers detect every nonzero vector in that part: a row can select any nonzero upper column and send it into U. E acts trivially on S,Y, and F also fixes Y. Thus Z(P₀)=U⊕Y. For the second center, work modulo U⊕Y: the F commutators of S land in U exactly on D⊕U, while its action on M forces the three bottom coordinates to vanish (otherwise a nonzero upper coordinate of M appears). Transfers on the surviving upper coordinates of M land in U, which is now allowed. Hence
```
Z₁(P₀) = U ⊕ Y                     (dimension 5),
Z₂(P₀) = D ⊕ U ⊕ M_up ⊕ Y         (dimension 15).
```
The independent B₀ adds three dimensions to both. The third center is all of P by class three.

Finally, multiplying a lift F_vE_c by an element of N does not change its p-th power. The linear conjugation on N is unipotent with difference operator cubing to zero (by the class-three filtration), and the p-term sum I+g+⋯+g^(p−1) vanishes since p≥5. As the chosen F and E lifts commute, the power of their product is exactly U_v. It depends only on the projected lower translation, so gives the stated homomorphism and element counts. Its image U is the last commutator group by the known lower central series. The finite p-group identity Φ(P)=P^p[P,P] then gives the Frattini statement. In particular the final upper directions can be reached *both* by two successive commutators and by a single p-th power; this is a stronger exact comparison than the stopping time or the core size.