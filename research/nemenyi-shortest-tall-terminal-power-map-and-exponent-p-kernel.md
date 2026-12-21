# The shortest tall terminal has a canonical two-direction power quotient

Take p≥5 and remove the two common complete companions from the (e,T)=(3,4) terminal. Put P=O_p(AGL₃(k)×K(0)), k=F_p. The [relative terminal comparison](https://github.com/eliottcassidy2000/math/blob/e581c1745a76af931f35e6cbb6c6a857e641a70c/research/hadamard-aut-rung-seven-shortest-tall-versus-narrow-p-core.md) gives |P|=p^28, class three, and lower central subgroup dimensions 12 and 2. The power structure identifies an additional intrinsic mark:
```
P^p = γ₃(P) = Z(P) ∩ γ₂(P) ≅ k²,
|Z(P)| = p^8,
|{x∈P : x^p=1}| = p^26,
#{x∈P : |x|=p²} = (p²−1)p^26.
```
The p-th power map is a homomorphism identifying exactly the original two-dimensional F-translation projection. Its kernel is itself an exponent-p class-two group, with commutator rank three and center rank fourteen.

## Power map

Use the model in the cited comparison: the abelian kernel of O_p(K(0)) is N=S⊕M⊕Y, with S=sl₃(k), M=W_F⊗k³ and Y=k³. The quotient is the product of elementary F-translations k² and E-translations k³. Use the commuting lifts F_v=1+U_v over Z/p² and order-p E-translations E_c. The F and E lifts commute with each other because the outer E fixes the chosen section over F. Every element of P is n F_v E_c z with n∈N, z in the elementary affine companion's translation group. Let A denote conjugation by F_vE_c on N. Since [P,N]⊂γ₂(P) and γ₄(P)=1, (A−1)³=0 on N. In characteristic p the norm I+A+⋯+A^(p−1)=(A−1)^(p−1) vanishes since p≥5. Therefore
```
(n F_v E_c z)^p = F_v^p = 1+pU_v.
```
The displayed map is the F-translation quotient followed by an isomorphism to the upper-vector space U⊂S. This equals γ₃(P) by the existing commutator computation. In particular the exponent is p²; the count follows from the equal fibers of the quotient. Also Φ(P)=P^pγ₂(P)=γ₂(P); the exact minimum number of generators is 16.

## Two centers and the kernel

A central element cannot project nontrivially to F-translations, since those act nontrivially on S and E acts trivially on S. With that projection zero it cannot project nontrivially to E-translations either, since any nonzero E-row gives a nonzero transfer M→S. In N the joint fixed space consists of U⊂S and all of Y, with no M contribution. Indeed a block matrix (A,b;c,d) in S commuting with all upper-right U_v has c=0 and A=dI₂; trace then forces 3d=0, and b is unrestricted. On M an E-row contracts the multiplicity coordinate and then applies the injective W_F→S arrow, so the intersection of row kernels is zero. Adjoining the independent three-dimensional affine translation core gives Z(P)=U⊕Y⊕k³ of dimension eight. Only U intersects γ₂(P).

For the power kernel, omit the F-translation lifts. The remaining E-translations have order p and commute, and their only nontrivial action is the transfer M→S. With E-row c and M matrix m the entire bracket is j(m(c)), where j:W_F→S is the one-way injective map from the [residual carry calculation](https://github.com/eliottcassidy2000/math/blob/3218af6a1835d4fdfc5d5ca22ac245907c5e131e/research/automorphism-tower-shortest-tall-carry-outer-agl3.md). Hence the kernel has derived group j(W_F) of dimension three. Its center comprises S⊕Y and the three affine-companion translations, with no row or M component, giving dimension fourteen. In particular all order-p elements form one characteristic subgroup, not a union of competing affine pieces.

The narrow relative terminal has elementary p-core, so its corresponding power map is zero. Thus equal first complete rung seven does not erase the integral lift: its two live directions are recoverable intrinsically as the last commutators *and* as power values in the tall endpoint. No existence or completion claim is made for taller seeds.
