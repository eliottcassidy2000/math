# The signed Hoffman–Singleton transport has 1728 ternary gluing digits

[The Hoffman–Singleton vertex triangle-incidence lattice is saturated](https://github.com/eliottcassidy2000/math/commit/098ded0614cc21b0f5c521e443a0639fe8444e33). The signed *edge* transport has a different integral question. Its first homology is free of rank 2976, but insisting that an integral cycle split into its triangle-boundary and orthogonal transport portions leaves exactly
\[
(\mathbb Z/3)^{1728}.
\]
Thus there is no topological torsion and no unsigned vertex-span torsion, yet the orthogonal splitting has a large, explicitly identified mixed register.

## Signed collapse and inherited metric

Use the tripartite graph \(K\) with the two switch-state charts \(U,V\) (350 states total) and the retained physical edge chart \(W\) (175 edges). A switch gives a triangle \((u,w,v)\). The [matching replay](https://github.com/eliottcassidy2000/math/commit/82b49d080950e5c1865a4bd7627a10fc75e37a8d) and the triangle-incidence calculation give 1,750 triangles and 5,250 chart edges, each chart edge in exactly one triangle. The graph is connected. Orient the two legs \(u\to w\to v\) and the switch \(u\to v\). Thus the boundary is \(b_f=(1,1,-1)\) on the three distinct edges of face \(f\); the \(b_f\)'s are orthogonal and have norm squared 3.

Let \(Z=Z_1(K;\mathbb Z)\), \(T=\bigoplus_f\mathbb Z b_f\), and \(L=Z\cap T^\perp\). Collapse each filled triangle along its switch edge. Its replacement path preserves connectivity and never uses another switch edge. The surviving graph \(B\) has 525 vertices and 3500 legs, so \(Z/T\simeq Z_1(B;\mathbb Z)\) is free of rank \(3500-525+1=2976\). Equivalently, from an integral cycle subtract the unique integer triangle combination that sets all switch coefficients to zero.

The orthogonal projection of a collapsed chain back into \(T^\perp\otimes\mathbb Q\) subtracts \((x+y)b_f/3\) from each local leg pair \((x,y)\). Its inherited squared norm on that pair is
\[
 x^2+y^2-\frac{(x+y)^2}{3}=\frac23(x^2-xy+y^2).
\]
This is the scaled \(A_2\) metric on the pair, restricted globally to cycle constraints. The ordinary quotient is integral; its preferred metric representative need not be.

## Exact size of the ternary overlap

A cycle splits integrally iff every \(\langle z,b_f\rangle\) is zero mod 3. Indeed the needed triangle coefficient is \(\langle z,b_f\rangle/3\). The image of this congruence map is thus \(Z/(T\oplus L)\), killed by 3. On collapsed cycles the map is
\[
 \psi:Z_1(B;\mathbb F_3)\longrightarrow\mathbb F_3^{1750},
 \qquad \psi(z)_f=x_f+y_f .
\]
Integral graph cycles surject onto the mod-3 cycle space, e.g. by an integral fundamental cycle basis.

The annihilator of the image is the exact relation to the *unsigned* calculation. A vector \(\alpha_f\) annihilates all cycles iff assigning \(\alpha_f\) to both oriented legs of face \(f\) makes a graph gradient. A potential \(p\) with this gradient satisfies
\[
 p(w)-p(u)=p(v)-p(w),\quad\text{hence}\quad p(u)+p(w)+p(v)=0\quad(\bmod3).
\]
The converse holds on every face, since each leg occurs only once. So the annihilator is \(\ker(C^\top\bmod3)\) for the unsigned vertex triangle map, modulo the constant potentials (the kernel of graph gradients). The verified rank of \(C\bmod3\) is 502, giving annihilator dimension \(525-502-1=22\). Thus \(\psi\) has rank \(1750-22=1728\), proving the claimed finite group. The arithmetic equality \(1728=12^3\) is only a count here, not an assertion about elliptic \(j\)-invariants.

The proof works for any connected tripartite switch system with the same unique-face edge condition: \(\dim_{\mathbb F_3} Z/(T\oplus L)=\#\text{faces}-\dim_{\mathbb F_3}\ker C^\top+1\). A general discriminant consequence is \(\operatorname{disc}(L)=3^{2\operatorname{rank}\psi-\#\text{faces}}\operatorname{disc}(Z)\); in this example the ratio is \(3^{1706}\). Here discriminants mean Gram determinants for the standard edge inner product. This is a finite pairing-and-gluing computation, not a global shtuka.
