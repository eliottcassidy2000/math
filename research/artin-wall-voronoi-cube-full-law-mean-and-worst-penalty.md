# The Artin wall lattice has an explicit projected-cube law

The [mandatory-wall limiting law](https://github.com/eliottcassidy2000/math/blob/68af9a43519dd89dfba6f79414a26fb109921ed4/research/hardy-artin-mandatory-wall-rounding-limiting-law.md) identifies the scaled surcharge with squared distance to the integer zero-sum lattice. Its Voronoi cell is a projected cube for **every** set of positive wall masses, not only equal ones. This gives the full limiting law, mean, and worst surcharge.

Let L_i>0, L=ΣL_i, p_i=L_i/L, m the number of segments, and Q(x)=Σ x_i²/L_i on H={Σx_i=0}. Set Pz=z−pΣz_i. The Voronoi cell of Λ=H∩Z^m for Q is P([-1/2,1/2]^m). Consequently, under the rational-independence condition of the limiting-law note:
- Pick I with probability p_i; put Z_I=1/2 and choose all other Z_j independently uniform on [-1/2,1/2]. The full limiting surcharge law is that of Σ Z_i²/L_i−(Σ Z_i)²/L.
- Its mean is (Σ1/L_i+(m−2)/L)/12.
- Its largest possible subsequential limit is (Σ1/L_i−(m mod 2)/L)/4; the smallest is zero.

The sampling law also gives the nearest-lattice **error covariance** directly: it is P diag((1+2p_i)/12) Pᵀ. These are statements for the normalized scalar rounding error, not for an arithmetic binning change.

## Why only pairwise exchanges matter

The Voronoi inequalities from v=e_i−e_j are
```
|x_i/L_i − x_j/L_j| ≤ (1/L_i+1/L_j)/2.
```
For an arbitrary v∈Λ, decompose it by transferring units from its negative coordinates to its positive coordinates. The chosen root vectors have pairwise nonnegative weighted inner products, since no coordinate changes sign across them. Thus the sum of their inequalities is at least as strong as the inequality ⟨x,v⟩≤Q(v)/2. The displayed pair inequalities suffice. Equivalently the intervals of λ for which |x_i+λ L_i|≤1/2 intersect pairwise. They are real intervals, so they share a point, exactly stating x∈P([-1/2,1/2]^m).

Every fiber line in direction p exits the cube through a unique positive face apart from a null boundary. Hence projecting the m faces Z_i=1/2 partitions the cell into parallelepipeds. The (m−1)-dimensional Jacobian on face i is √m·p_i in the ordinary Euclidean measure on H: the signed minors of its projected coordinate vectors have common magnitude p_i. Equivalently this follows from the cofactor matrix of the rank-(m−1) projection P. The weighted metric multiplies all these volumes by the same constant. The projected uniform top faces therefore have the stated mixture weights.

The identity Q(PZ)=ΣZ_i²/L_i−(ΣZ_i)²/L follows by completing the square. Conditional on face i, diagonal moments are 1/4 there and 1/12 elsewhere; cross second moments vanish. Averaging yields the mean and covariance, with P E[Z]=0. The largest value of the positive-semidefinite quadratic on a cube occurs at a vertex. At a vertex its first term is fixed and the second is smallest with as balanced signs as possible, giving the parity term in the maximum. Equidistribution makes every cell neighborhood appear along a subsequence, so this is also the largest subsequential limit.

The m=2 formulas reduce to Hardy's K/12 mean and K/4 cutoff. For three equal segment masses ℓ, the mean is 5/(18ℓ) and the cutoff is 2/(3ℓ); these are the equal-weight geometric values even though rationally equal mass fractions need not sample the whole cell. The projected-cell law assumes the stated torus equidistribution; for resonant masses it describes the ambient geometry, not necessarily the orbit law.
