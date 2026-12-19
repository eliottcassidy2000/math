# Solid parity in Pollock: six-point bound, and the surviving tetrahedral term

This is a restriction on a proof strategy, not a resolution of either Pollock conjecture. The starting point is the cyclic permutation of the three spatial coordinates (the OEE chart), together with the two parity sheets of the signed cube. The [preceding parity-solid and tournament note](./cauchy-parity-solids-tournament-cube-petersen-routing.md) tracks the corresponding FCC/BCC residues, mixed attachment hexagon and Petersen ports.

## 1. Sharp barrier for cancelling the odd terms

Let f(t)=alpha*t^3+beta*t, alpha nonzero, and let distinct spatial vectors v_i span R^d. Put L_i(x)=v_i dot x. Ask for an identity that removes every linear and cubic term in x from sum_i w_i f(A+L_i(x)), with fixed positive weights w_i; A is a variable. The odd-moment conditions are sum w_i L_i=0 and sum w_i L_i^3=0. Polarizing the latter gives orthogonality of the linear and quadratic evaluation spaces in R^N with the w-weighted inner product. The linear space has dimension d. So does at least a d-dimensional subspace of the quadratic space: choose d independent nodes, transform them into coordinate vectors, and evaluate the d coordinate squares there. Hence N >= 2d.

At equality those coordinate squares span the quadratic evaluation space, and restriction to the basis nodes is injective on it. All mixed coordinate products vanish there, hence vanish on every node. All nodes lie on the d basis lines. Zero first moment needs at least two nodes on each line, so there are exactly two and no zero node. For signed lengths a and -b on a line, the first and third moment equations give w_+ a=w_- b and w_+ a^3=w_- b^3. Thus a=b and w_+=w_-. Conversely such a cross-polytope of pairs cancels the odd terms. A spatial center used as a correction cannot help the rank bound, since it contributes zero to both evaluation spaces.

Consequently five affine slots cannot support an exact three-dimensional, odd-term-free Pollock reduction of this type, regardless of parity tuning. Six noncentral slots suffice and their geometry is forced up to a linear map. A correction gives the familiar 6+1 format: [Brady, Sums of Seven Octahedral Numbers](https://arxiv.org/abs/1509.04316) uses three antipodal pairs with independently chosen centers and proves the seven-term conjecture for N > exp(107). The lower bound here is the degree-three moment argument familiar from cubature; the parity and integral classification below specialize it to this project. See [Sawa, Hirao and Kageyama, Cubature formulas in numerical analysis and Euclidean tight designs](https://doi.org/10.1016/j.ejc.2009.10.001) for the cubature connection.

## 2. Every primitive equal-weight cyclic isotropic equality case

Suppose d=3 and the six noncentral nodes have equal weights, integer coordinates, are invariant under cyclic rotation R, and have scalar covariance. They are necessarily {±v, ±Rv, ±R²v}: R must cycle the three lines because its real eigenspace is only one-dimensional. Scalar covariance now says the three vectors are orthogonal, or ab+bc+ca=0 for v=(a,b,c).

Up to overall sign, the primitive integer solutions are

    v=(mn, m(m-n), n(n-m)),  gcd(m,n)=1,
    L=m²-mn+n²,  |v|²=L².

Indeed, unless a=0 (coordinate-axis cases), a+b cannot vanish; write (a+b)/a=m/n in lowest terms. Then b/a=(m-n)/n and c/a=-(m-n)/m; integrality forces mn to divide a, and primitivity forces the quotient to be ±1. Modulo 2, the orthogonality condition allows only zero or one odd coordinate, and primitivity excludes zero. Thus the six nodes occupy exactly the three weight-one parity classes, each twice. They cannot hit the all-odd class of the FCC sheet. For example (m,n)=(2,1),(3,2),(4,1) gives scales 3,7,13, all values of the hexagonal quadratic form, not new representations from numerical coincidence.

Put v,Rv,R²v in the rows of M. Then MM^T=L²I, so |det M|=L³ and adj M=±LM^T. Primitivity gives gcd(entries M)=1 and gcd(2x2 minors)=L. The integral Smith factors are (1,L,L²). In particular the parity substitution is invertible at every dyadic precision. At odd primes dividing L the rotated bank loses available integer offset triples, and cannot enlarge the ordinary common-center three-pair chart: its actual offsets lie in M Z³. This addresses the cyclic isotropic chart only, not independently moving the three centers or target-dependent nonlinear offsets.

## 3. What four vertices plus a fifth must retain

On the cube take the four signed vectors with product of signs epsilon. For Q=x²+y²+z² and P=xyz the sum of f along one such sheet is exactly

    4f(A)+12alpha*A*Q+24alpha*epsilon*P.

For T(t)=(t³-t)/6, t≥1, and O(t)=(2t³+t)/3 the exact cubic terms are respectively 4epsilon*P and 16epsilon*P; the square terms are 2A*Q and 8A*Q. The sheets agree on the quadratic read but differ by 8P or 32P. Thus at odd x,y,z the first unresolved sheet bit is at mod 16 (tetrahedral) or mod 64 (octahedral): their gap has valuation 3 or 5. More generally add v2(P) to these valuations for P nonzero. Setting P=0 makes the two sheets agree but drops a spatial degree of freedom. The formula with tetrahedral correction T(u) is exact with five nonnegative tetrahedral terms whenever u≥1 and the four actual arguments are ≥1; the simple sufficient condition A>|x|+|y|+|z| ensures that. What remains unproved is coverage of every target N by that mixed cubic formula, or a larger family of positive five-term identities. Repeated centers or varying centers are distinct questions.

Cross-check: 15,728 coprime parameter pairs in [-80,80]² satisfy the orthogonality, length and parity identities. Direct substitution checks 127,426 sheet identities for the two polynomials, centers 0..28 and x,y,z in [-6,6].
