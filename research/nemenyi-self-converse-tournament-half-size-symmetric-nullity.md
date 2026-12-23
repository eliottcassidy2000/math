# Self-converse tournament nullity is a half-size symmetric matrix law

Standalone mathematics pass 000079 (manifest worst-case max-cut OWF; source methods excluded). This gives a literal matrix dictionary for the user's reflective tournament metagraph.

Fix a maximum-pair converse involution R on n=2k or 2k+1 vertices, choose uniformly among labeled tournaments having this converse, and form their zero-diagonal adjacency A over F2. Then:
* At n=2k, nullity(A) is the nullity of a uniform symmetric k×k matrix K conditioned on trace(K)=binom(k,2) mod2.
* At n=2k+1, nullity(A) is the nullity of a uniform symmetric (k+1)×(k+1) matrix with last diagonal k mod2 and trace of its top k×k block binom(k,2) mod2.
These exact laws have a simpler mixture form. Let m=k or k+1 respectively. With probability w use a uniform alternating m×m matrix; otherwise use a uniform symmetric unrestricted (m−1)×(m−1) matrix. The resulting nullity law is exactly that of A. Here
 w=2^(1−k) if n even and k≡0,1 mod4, or n odd and k≡0 mod4; w=0 otherwise.
This reduces the entire reflective tournament rank problem to ordinary symmetric/alternating matrices, and gives limiting laws for uniformly UNLABELLED self-converse tournaments too (asymptotic rigidity from the preceding theorem).

## Exact block construction
Use pair basis v_i=e_i+f_i,w_i=e_i, and z the central fixed vertex when odd. Then N=R+I maps w→v, v→0, z→0. The converse condition RAR=A^t=A+I+J implies NA+AN+NAN=I+J.

For even order the latter forces A in this basis to be
  A=[[B,C],[I,B+I+J_k]].
Use the exact quadratic condition x^t_original A x_original=q(x_original)=binom(weight,2) mod2. The dot Gram in pair coordinates is [[0,I],[I,I]] and q(x,y)=Σx_i+q_k(y)+x·y. Comparing cross terms and the y-quadratic gives B+B^t=I+J_k (B is an arbitrary marked tournament, with free diagonal), C symmetric with diag C=diag B, and B+I+J_k=B^t. Conversely these conditions imply every required adjacency condition, so choosing B and off-diagonal entries of C independently uniformly is exactly the fixed-R model.

Eliminating x from A(x,y)=0 gives nullity of K=B B^t+C. This matrix is symmetric, uniform conditional on B's off-diagonal score parity vector as its diagonal. Indeed (BB^t)_ii is row-weight parity, and C's diagonal cancels B's own diagonal. The off-diagonal C entries form an independent fair bank. The parity vector of a uniform tournament on k vertices is uniformly distributed over the entire affine hyperplane with total binom(k,2) mod2: changing an arc toggles its two endpoint bits and the incidence matrix spans the even subspace. Therefore K is uniform over symmetric matrices of the claimed trace.

For odd order the extra column/row equations from NA+AN+NAN and q give exactly
  A=[[B,C,f],[I,B^t,1],[1^t,f^t,0]],
with B,C as above and f an independent uniform vector. The last diagonal is zero in original coordinates; the cross y,z condition gives the same f in the two positions. Eliminating x=B^t y+1 z leaves the symmetric matrix
 K'=[[BB^t+C, B1+f],[(B1+f)^t,k mod2]].
The added off-diagonal vector B1+f is uniform independent of the top block. This proves the second stated exact law.

## Collapse to standard distributions
If the diagonal is zero, the reduced symmetric matrix is uniform alternating. Otherwise every fixed nonzero diagonal gives the same nullity law by invertible congruence: in characteristic two x^t K x is the diagonal linear functional, so an invertible basis change carries it to the last coordinate. Conditional on that basis the matrix is uniform among
 [[L,b],[b^t,1]],
with L alternating, b independent uniform. Schur complement gives nullity(L+bb^t). Its diagonal is b, and conditional on b its off-diagonals are fair independent, hence it is an unrestricted symmetric matrix of size m−1. The probability of the exceptional zero diagonal is precisely the w given above.

For a useful exact moment formula, if a uniform symmetric m×m matrix has a fixed diagonal d, the expected number of d_0-dimensional kernel subspaces equals the number of d_0-subspaces of d^⊥ times 2^[binom(m−d_0,2)−binom(m,2)]. This follows because a kernel W must have the diagonal functional zero on it; adapt a basis and the remaining free off-diagonal bank is exactly size binom(m−d_0,2). Gaussian binomial inversion gives the whole nullity law without matrix enumeration.

## Independent controls
Exhaustively generated all fixed-R labeled tournaments at n=2..7 and obtained nullity counts:
 n2:(0,2); n3:(2,2); n4:(8,8); n5:(32,24,8); n6:(256,192,64); n7:(1792,1792,448,64).
The mixture formula matches all of them. Leading zero-nullity bins need not be positive at small n (n2 is always nilpotent). The epochal parity stratum is therefore an actual half-size symmetric-matrix shadow, not a vague geometric analogy.

Three archive roots: the two staircase tournament tilings of the square binary matrix, the 3+1 center in odd size (one physical central diagonal survives reduction), and Hardy's opposite-diagonal Witt joint rank law. The previous nilpotent converse centralizer count is a stricter event; the current proof gives all ranks of the full uniform fixed-converse ensemble.

Preceding unlabelled rigidity proof https://github.com/eliottcassidy2000/math/commit/5b0fb912606266799c84d1dfa93a4160c22a4352 .
