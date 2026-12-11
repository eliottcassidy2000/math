# The eleven-mark Brauer defect is a directional nonsplit module

Dec 11, 2026. [Hadamard's integral comparison](https://github.com/eliottcassidy2000/math/blob/466d25f7fca7b5d118ef738a6f51b4d38aebaecd/05-knowledge/results/hadamard_petersen_dodecahedron_integral_brauer_index_20261211.md) has five elementary factors of 3. Those five coordinates are not five independent trivial defects. The corresponding comparison module is the same for every determinant-minimal map, and has a nonsplit, directional structure.

Let \(k=\mathbb F_3\), \(V=k^{10}_0\) be the nine-dimensional duad zero-sum space, and \(A=k^5_0\) the cube-label zero-sum space. If \(R\) is cube incidence into duads, let \(W=R(A)\). The mod-3 cokernel of every determinant-minimal integral comparison \(M:\mathbb Z[Y]\to\mathbb Z[X]\) is
\[
 C=V/W,\qquad 0\longrightarrow k\longrightarrow C\longrightarrow A\longrightarrow0,
\]
a **nonsplit** exact sequence of \(A_5\)-modules. In particular \(C\) and its dual are not isomorphic. For the reverse transpose comparison the defect is \(C^*\), with the extension direction reversed. This is an actual direction-sensitive obstruction in the common finite lattice, not a proof of absolute descent.

## The quotient is forced

The dot product on V is nondegenerate because \(10\not\equiv0\bmod3\). The map R is injective on all five label coordinates: vanishing of all pair sums forces every coordinate zero in odd characteristic. The Gram identity \(R^\mathsf TR=3I+J\) makes W totally isotropic of dimension four. A minimal comparison has its cube incidence parameter difference a unit at 3, by Hadamard's determinant formula, so the image of cube zero-sum inputs is exactly W. Axis zero-sum inputs add nothing to this subspace: their combined image with W is totally isotropic, and dimension four is already maximal in V.

Write \(k[X]=k^2\oplus V\) using the extra mark and the constant duad line. The two sum constraints on the input give a subspace mapping into W. In Hadamard's six parameters \(a,b,c,d,e,f\), the projected map on the two input sums has matrix \([a,b;c,2(e+f)]\) modulo 3: the lower constant projection is the sum over the ten duads divided by 10, and the two column sums are \(4c+6d,5e+5f\). The determinant of this matrix is the factor \(5a(e+f)-2b(2c+3d)\) reduced modulo 3, a unit for every minimal comparison. The image therefore projects onto the whole \(k^2\); since the full comparison has rank six, its intersection with V is exactly W. Hence the cokernel is \(V/W\), canonically with respect to the marked duad realization, even though the map can vary.

The dot product gives \(V/W\twoheadrightarrow W^*\) with kernel \(W^\perp/W\) of dimension one. That line is trivial as an \(A_5\)-module, since \(A_5\) is perfect. Also \(W^*\cong A\) using the nondegenerate label dot product (\(5\not\equiv0\bmod3\)). If this extension split, C would have a nonzero invariant functional. But \(C^*\cong W^\perp\subset V\), and V has no nonzero invariant vector: the only invariant duad vectors are constants, which are not zero-sum in characteristic 3. Thus the extension is nonsplit. Moreover \(C^{A_5}\) is precisely its trivial line, since A has no invariants, whereas \((C^*)^{A_5}=0\). This proves directionality without choosing an isomorphism of composition factors.

## The actual marked Bockstein

For an element in \(\ker(M\bmod3)\), lift it to y integrally and read \(My/3\) in the mod-3 cokernel. The class is independent of the lift because changing y by \(3z\) adds \(Mz\), and the map is equivariant. The Smith factors \(1^6,3^5\) make this Bockstein an isomorphism from the mod-3 kernel to C: in diagonal coordinates it is the identity on each of the five factor-3 directions. Transposition then gives reverse cokernel dual to this kernel, namely \(C^*\). The integer determinant misses both the nonsplit extension and the distinction between the two directions; the quotient together with this Bockstein retains them.

One can also measure the scalar roundtrip constraint: \(3M^{-1}\) is integral by the same Smith form, but its determinant is \(3^6\), not \(3^5\). Thus a minimal comparison and its exact integral scalar-3 inverse cannot both minimize their own determinant. A separately optimized reverse map such as \(M^\mathsf T\) is not the same as that inverse.


The nonsplit class is unique up to a scalar. Indeed \(k^5=\operatorname{Ind}_{A_4}^{A_5}k=k\oplus A\), and \(A\cong A^*\). Shapiro gives \(H^1(A_5;k^5)=H^1(A_4;k)\cong k\) via \(A_4^{\rm ab}=C_3\), while \(H^1(A_5;k)=0\). Hence \(\operatorname{Ext}^1_{k[A_5]}(A,k)=H^1(A_5;A^*)\) has dimension one. The observed extension is its nonzero projective class, not an arbitrary choice of five coordinates.


## All cyclic readings miss the direction; an S_3 restriction detects it

For every cyclic subgroup of \(A_5\), the two directional defects \(C,C^*\) are isomorphic on restriction. Every element of \(A_5\) is conjugate to its inverse: for a 3-cycle reverse it by a transposition and use the two unused labels for a second transposition; a reversed 5-cycle uses two transpositions; the involutions are self-inverse. Thus the matrix of g on C is similar to its inverse, and every matrix is similar to its transpose over its ground field. This gives the cyclic restriction claim even for the nonsemisimple order-3 generator.

In contrast take the order-six subgroup \(S\cong S_3\) normalizing a 3-cycle. Its cube-label orbits have sizes 3 and 2, so \(A^S\) has dimension one: invariants are constant on each orbit and the sum-zero condition kills the size-two value. Also \(H^1(S;k)=\operatorname{Hom}(S^{\rm ab},k)=0\), since the abelianization has order two. The long exact sequence of \(0\to k\to C\to A\to0\) therefore gives \(\dim C^S=2\).

On duads the S-orbits are the within-triple duads, the mixed duads, and the one outside duad, of sizes \(3,6,1\). An invariant vector in \(V\) is assigned values \(u,v,0\) on those three orbits. To lie in \(W^\perp\) its cube incidence sums must all be equal: each triple label gives \(2u+2v\), while each outside label gives \(3v=0\). Hence \(v=-u\), so \(\dim(C^*)^S=\dim(W^\perp)^S=1\). The two directions differ on this noncyclic subgroup. It is smallest by order: the only noncyclic subgroup of order less than six in \(A_5\) is a Klein four group, whose representations in odd characteristic split into self-dual sign lines. Thus a joint pair of group elements already reveals a comparison defect that **every single cyclic test misses**.
