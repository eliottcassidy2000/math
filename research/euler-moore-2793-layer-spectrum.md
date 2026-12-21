# The 2,793-site equality layer has an exact six-value spectrum

Assume the mass-57 projective-plane support in a hypothetical degree-57 Moore graph. Use the [three layers](https://github.com/eliottcassidy2000/math/blob/2c310dd92c2a0a70b5fb08f20ed2e0d7eb30f908/research/euler-moore-equality-plane-343-resolution.md): S (the 114 plane vertices), X (2,793 nonincident point–line pairs), and R (343 residual sites). Write K for the plane adjacency, L for the adjacency induced on X, B for X-by-S incidence, and D for X-by-R incidence. Then

| Eigenvalue of L | Multiplicity | Register |
| --- | ---: | --- |
| 48 | 1 | constants |
| −1 | 342 | residual design |
| −1−√7 | 56 | plane |
| −1+√7 | 56 | plane |
| 7 | 1274 | remaining Moore directions |
| −8 | 1064 | remaining Moore directions |

The exact Moore identity A²+A−56I=J reads on the X,R block as LD=J−D, because R is independent and has no edges to S. The columns of D have Gram matrix DᵀD=56I+J: every R-site has degree 57 and two sites have one common block. Thus D embeds the R sum-zero space with eigenvalue −1.

On the X,S block the same identity gives LB=J−B−BK. On the plane mean-zero eigenspaces of K of eigenvalues ±√7, B is injective: BᵀB has diagonal blocks 49I and off-diagonal blocks equal to nonincidence, or J−N if N is the incidence matrix of the plane. On these spaces BᵀB acts by 49∓√7. The plane sign vector, by contrast, is killed by B; its two shore values cancel on each nonincident pair. The ±√7 spaces each have dimension 56 by NNᵀ=7I+J. Their images are orthogonal to the D-register (already by the distinct real L eigenvalues) and to the constants. Their eigenvalues are −1∓√7. L has degree 48 from the layer count.

The orthogonal complement of these spaces has dimension 2338 and is annihilated by Bᵀ and Dᵀ. To see that these maps have no further directions, note that both columns systems send constants to constants; B sees only the constants and the two √7 spaces, and D sees only the constants and the residual sum-zero space. On this complement the X,X block equation L²+L−56I=J−BBᵀ−DDᵀ reduces to the Moore polynomial. Thus the remaining eigenvalues are 7 and −8. Trace zero gives 7f−8g=406, with f+g=2338, so f=1274 and g=1064.

The plane resolution and the residual-design resolution therefore survive as genuinely different orthogonal directions in the same comparison layer. This is a conditional structural constraint, not a Moore existence claim.
