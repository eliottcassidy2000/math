# Two marked Petersen seams have an exact positive bivariate factorization

In the [nine-clock exchange tree](https://github.com/eliottcassidy2000/math/blob/b4d85904c04a86c0383df564c07480efe31b8291/research/paley-nine-petersen-seam-and-vertex-degree-laws.md), fix different symbols a,b. Write X_a,X_b for their seam crossing counts. The full, *unconditional* joint generating function is
```
E[x^X_a y^X_b] = x^5 y^5 · (1+x+y)/3 · ((xy+2x+2y)/5)^2 · (W/225)^3,
W=18+30(x+y)+12(x²+y²)+65xy+25(x²y+xy²)+8x²y².
```
Thus one genuine two-channel block has polynomial (1+x+y)/3, two independent blocks have (xy+2x+2y)/5, and three independent blocks have W/225. This is a law for the two named counts, not a statement that the underlying switch sets split into independent edge boxes.

Specializing y=1 gives the old one-seam law because W(x,1)=15(x+2)(3x+2). The total X_a+X_b is at least twelve; at twelve the three possible ordered splits (5,7),(6,6),(7,5) have probabilities in ratio 1:2:1. Conditioning on X_a=5 recovers the [conditional law and divisor-gauge comparison](https://github.com/eliottcassidy2000/math/blob/1ef4ca87d3bee700f9dc27c9a78c1dad0af49f81/research/gauss-nine-clock-conditional-five-seams-divisor-involutions.md). The unconditional covariance is −94/225, either from the factors or from S6 symmetry and the constant sum of 56 over the six seams.

## Four S4 lumps carry the determinant

Label KG(6,2) by O=ab; A_i=ai and B_i=bi for i among the remaining four symbols; and C_{ij}=ij. Give each edge weight x or y for each respective seam it crosses, hence weight xy if it crosses both. The only edge types are O–C (6 of weight xy), A–B (12 of weight xy), A–C (12 of weight x), B–C (12 of weight y), and opposite pairs within C (3 of weight 1).

The constant-on-lumps module gives the weighted four-vertex aggregate graph. Its tree polynomial is 6xy times the three-tree polynomial of the triangle with weights 12xy,12x,12y. For the full cofactor, divide that aggregate tree polynomial by the product of the lump sizes 1·4·4·6=96. To check this normalization, the symmetric constant-block Laplacian is the aggregate Laplacian conjugated on both sides by diag(1,4,4,6)^(-1/2). Its kernel vector has squared norm 15. The cofactor equals its product of nonzero eigenvalues times the corresponding lump size divided by 15; on the other hand the cofactor is the aggregate tree polynomial divided by the product of the other sizes. After the final full-graph division by 15 this yields the claimed factor 9x²y²(1+x+y).

For the two-dimensional C-only module orthogonal to the symbol incidence image, the complement-pair permutation acts as +1, giving eigenvalue xy+2x+2y. On the three copies of the S4 standard module, the block (repeated three times) is
```
[3x(y+1)  xy        sqrt(2)x      ]
[xy       3y(x+1)  sqrt(2)y      ]
[sqrt(2)x sqrt(2)y xy+2x+2y+2    ]
```
because the duad incidence has Gram 2I+J, and complement acts as −1 on its nonconstant symbol image. The exact determinant is xyW. Divide the full tree polynomial by its value at (1,1)=7688671875. Positivity of the factor coefficients gives the independent-bivariate-block interpretation without introducing latent edge independence. This retains the two marked contractions and continues the earlier [Petersen face arithmetic and erasures](https://github.com/eliottcassidy2000/math/blob/1e27e81d21b2f655d99ae5340c82456744294faa/research/gauss-petersen-hemi-icosahedral-erasure-arithmetic.md), not a claim of a global Frobenius model.
