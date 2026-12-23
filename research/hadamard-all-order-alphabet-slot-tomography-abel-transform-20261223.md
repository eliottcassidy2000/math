# All-order alphabet tomography of hidden slot multiplicities (Abel–Touchard transform)

Euler's cancellation 3B−4T=8 sum_v 3^deg(v) (seminar 1798033718.473379) is the first nontrivial row of an invertible transform at EVERY excess order, not an isolated two-bit/trit comparison. Use the [simultaneous lift kernel](https://github.com/eliottcassidy2000/math/commit/3b56c85db2b0849d145b310f915b4838ef2588e0).

For a fixed sharp base block graph H and excess r, let λ run over integer partitions of r. For each weak composition a_v of r with positive entries having multiset λ define K_H(a)=prod_v(1+a_v)^t_v prod_B(1+sum_{v∈B}a_v)^(|B|−2), and let Φ_λ be the sum of this K over such weak compositions. This is the unlabeled slot-size PATTERN moment, retaining old joint clique corrections; it need not depend only on vertex degrees. In particular Φ_(r)=sum_v(r+1)^deg(v).

**Theorem.** The entire vector Φ_λ is uniquely recoverable over Q from the actual lift counts L_μ for every appended alphabet bank whose positive excess partition is μ⊢r. Exactly p(r) distinct bank profiles suffice, irrespective of base size. For a base with m words the moments of length>m are zero, so the system may be overdetermined. The theorem is about aggregate slot-pattern moments, not individual lifted families.

## Proof by symmetric functions

For a fixed number D of new named alphabets define the homogeneous polynomial
 f_j(x_1,...,x_D)=sum_{a_1+...+a_D=j} W(a_1,...,a_D) x_1^a_1...x_D^a_D,
where W is the local sharp-family factor from the simultaneous kernel. This is stable under adding zero variables, since singleton alphabet factors cancel. Thus treat f_j as a symmetric function. The global lift identity is
 L_μ / prod_i(μ_i+1)! = [x^μ] sum_{λ⊢r} Φ_λ prod_{j∈λ} f_j(x).
Indeed allocate the local excesses inside each fiber; the sum of excesses at that vertex is its slot size minus one, all old-clique factors depend only on these local total excesses, and the local factors generate their named color allocation. This is precisely the simultaneous-kernel sum regrouped by slot pattern.

The basis statement is forced by the Abel exponential. Let s=j+1 and T(z) be the unique formal series T=z exp(−T), zero constant term. Formal univariate Lagrange inversion gives
 [z^a] exp(sT(z))=s(s−a)^(a−1)/a! for a>=1, constant1,
 [z^a] T(z)=(-a)^(a−1)/a! .
In the coefficient range a<=j these factors are well-defined (s−a>=1). From W=s^(D−2)prod_i(s−a_i)^(a_i−1)/a_i!,
 f_j = s^(−2) [z^j] exp(s sum_i T(x_i z))
     = s^(−2) [z^j] exp(s sum_{a>=1} (-a)^(a−1) p_a z^a/a!),
where p_a=sum_i x_i^a. In particular the coefficient of p_j in f_j is
 (-j)^(j−1)/((j+1)j!),
nonzero, and every other term is a polynomial in p_1,...,p_(j−1). Induction shows the f_j generate Q[p_1,p_2,...] freely and form a triangular polynomial coordinate change. The products f_λ for λ⊢r are therefore a basis of the degree-r symmetric functions. Their monomial coefficient matrix indexed by μ⊢r is invertible: [x^μ] reads precisely the coefficient of the monomial symmetric function m_μ (use >=r variables, padding inactive coordinates freely). Multiplication by the nonzero factorial row factors preserves invertibility. This proves the theorem at every order.

More explicitly the determinant in the power-sum basis has magnitude prod_{λ⊢r} prod_{j∈λ} j^(j−1)/((j+1) j!), because replacing p_j with lower products refines that part. Conversion to monomial basis has nonzero triangular diagonal prod_m multiplicity_m(λ)!, via assigning power-sum factors to distinct variables; grouping factors coarsens partitions. Hence the absolute determinant of the ACTUAL integer/rational lift matrix is the product of these two magnitudes and prod_{μ⊢r} prod_{i}(μ_i+1)!. This supplies an exact all-order invertibility certificate rather than numerical rank.

## Small r

r=2, rows μ=(2),(1,1), columns λ=(2),(1,1):
 [[1,3/2],[4,2]], determinant −4. Thus 3L_(1,1)−4L_(2)=8 Φ_(2), Euler's cancellation. In the degree-matched previous example Φ_(2)=78, so the actual two-binary lift counts are 864 and 888 (3B=4T+624).

r=3, rows and columns ordered (3),(2,1),(1,1,1):
 [[1,2,3],[12,7,9/2],[32,12,6]], determinant −108. These entries can be checked directly by allocating the three units. The single-slot moment reads 
 Φ_(3) = (−12 L_(3)+24 L_(2,1)−12 L_(1,1,1))/(−108) = (L_(3)−2 L_(2,1)+L_(1,1,1))/9.
 Consequently comparing a quaternary, a ternary+binary, and three binaries exactly extracts sum_v 4^deg(v). The other two moments recover distinct-pair and distinct-triple mixed clique contributions. The negative determinant arises from the alternating Abel coefficient, not a failed gluing.

## Atlas import

* [Curried Pascal zero-defect horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md): replacing successive coordinate detail with a basis in homogeneous symmetric functions is a literal currying operation on partition profiles; the invertible triangular diagonal provides its no-loss certificate.
* [Product Ferrers profiles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-product-ferrers-profile-brackets.md): the positive parts λ store repeated slot allocations; contrasting μ banks recovers their mixed weighted moments, no individual enumeration needed.
* [Hidden mixed directions](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction): ordinary degree recovers Φ_(r) but not the other entries, and the complete joint transform supplies exactly those remaining partition coordinates. The pseudo-Pythagorean two-leg cancellation is now an exact all-order Abel-coordinate recursion.
* Euler's two-bit vs one-trit cancellation is the base case, not a generic assertion that unrelated numeric coincidences imply equivalence.

This formal finite transform is valid for the canonical sharp forest class. It is not a solution of an unrestricted conjecture about arbitrary tournaments or absolute shtukas.
