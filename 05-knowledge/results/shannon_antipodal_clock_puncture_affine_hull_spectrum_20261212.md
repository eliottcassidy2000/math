# Affine hull dimensions and the third output direction

Following [Cauchy's completion census](https://github.com/eliottcassidy2000/math/commit/290feaa4d783af508601f198d79f2f30b77d8d9c), the 3,057,647,616 ordered two-bit perfect completions of this affine 13-digit puncture have the following affine hull dimensions in the 15-cube.

| Dimension | Ordered completions |
|---:|---:|
| 11 | 3,456 |
| 12 | 21,223,296 |
| 13 | 3,036,420,864 |

In dimension 12 the sole affine relation involving the outputs reads either bit or their XOR, with exactly 7,074,432 cases of each type. This is an abstract completion theorem, not a source of physical clock digits.

## A free action on the three output directions

Write R for the affine input space of dimension 11, F and H for the appended functions, and S for the parity of the input. Add P=S+F+H, the total parity of the 15-bit word. The extended code has distance at least four, so deleting any one of F,H,P leaves the same inputs and an output code of distance at least three. Its size 2^11 fills the 15-cube with radius-one balls. Thus permuting the three outputs before deleting the third gives an S3 action on the marked completions. It realizes all three directions F, H, F+H modulo affine functions. The action is free: if two of the three actual functions coincided, we could bring them into the two output slots. But the four input neighbors of an exterior word are pairwise at distance two, requiring all four distinct output pairs. Coincident outputs would give only two.

## Per-direction count

Use Cauchy's coordinates: the zero-check bit u, the common group parity t, and three antipodal class addresses X_i in F2^2. Fix affine origins on the two parity slices. The two outputs are F=u+g_t(X) and H=u+eta_t(X), where every line of g is balanced, and eta properly colors the graph joining the equal labels on each line.

If F is affine, all three group slopes must be nonzero. There are 27 simultaneous slope choices and four offset choices across the two t slices. The equal-label graph on either table is a union of eight 3-cubes: the three independent edge moves add the respective slopes' nonzero kernel vectors. Hence each slice has 256 possible last-bit colorings. The number with F affine is 27*4*256^2=7,077,888. If H is also affine, its slope on each axis must be nonzero and distinct from F's, so there are 2^3 choices of second slopes and four offsets, giving 3,456 both-affine pairs.

A direct XOR count gives a normal form. If F+H is affine, it must toggle across each equal-label edge, so each of its group slopes is nonzero. In coordinates (x_i,y_i) where its slope is the sum of the x_i, the condition on equal-label edges says changing y_i at fixed x_i must toggle g. Thus precisely the functions g_t = y_1+y_2+y_3+K_t(x_1,x_2,x_3) work, with arbitrary Boolean K_t, and eta=g plus the indicated affine function. This gives the same 256 choices per parity for a fixed XOR slope and offset. In particular a pair of nonlinear bits can preserve a linear direction jointly.

## Dimension count

The affine hull of the graph has dimension 11 plus the rank of the two output classes modulo affine functions on R. Indeed a nonzero output coefficient gives an additional affine constraint exactly when the corresponding linear combination of F,H is affine on R. If two of F,H,F+H are affine, all three are. Thus each of the three disjoint rank-one directions contributes 7,077,888-3,456. The remaining completions have rank two. For the quotient by the marked parity-output permutations alone, divide each row of the table by six; that quotient is not general code equivalence.
