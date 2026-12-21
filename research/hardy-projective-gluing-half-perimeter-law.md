# Even and odd gluing distances and their hidden half-perimeter register

This makes the atlas's [abstract Pythagorean triple](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) exact in the split quadratic comparison space. The operation here is *not* a Euclidean squared-distance identity. The two visible ingredients are intersection distance and parity, and a fourth register is needed to tell geometric overlap from cancellation. It extends [Euler's transverse third-gluing law](https://github.com/eliottcassidy2000/math/blob/a2bd1754c4f5d5a6489cfdedc3944a95a7229fdc/research/euler-projective-conditional-third-gluing-law.md) to every shell.

Let V=X⊕X* be split of dimension 2n over F_q, q odd. For maximal isotropics P,Q,W, write d(P,Q)=n−dim(P∩Q), and set z=d(P,Q), x=d(P,W), y=d(Q,W). In hyperbolic coordinates P=X, Q=I⊕I^0, where I=P∩Q has dimension n−z. Let A=P∩W have dimension n−x. In A^⊥/A the space W/A is transverse to X/A and is given by an alternating form B on A^0. Set D=(A+I)^0, b=dim D, j=dim(A∩I)=n−z−x+b. For a covector in D, its graph lift belongs to Q modulo A∩I precisely when it pairs to zero with D under B. Thus

    dim(W∩Q) = j + nullity(B|D)
    y = x + z − 2b + rank(B|D).

In particular t=rank(B|D)/2 is an integer, and (x+z−y)/2=b−t. The three triangle slacks at half-perimeter are b−t, x−b+t, z−b+t: all nonnegative integers, even with odd individual distances. The parity of y is the XOR of the parities of x,z. The extra register t measures how much geometric overlap b was lost to the alternating block. Tournament encoding: in an ordered basis each alternating coefficient supplies one free upper-triangular slot. When q=3 and the slots are constrained to ±1, those signs are tournament arrows. The shell law uses *all* coefficients (including zero) and therefore is not an ordinary tournament census.

## Exact census on a shell

For fixed b, there are [n−z choose j]_q [z choose b]_q q^((x−b)(z−b)) possible A. Choose A∩I, its projected (z−b)-plane in X/I, and a map from that plane into I/(A∩I). Then B|D is uniform, with q^(C(x,2)−C(b,2)) extensions for any given restriction. To count W for the three distances, sum over b with 0≤b≤min(x,z) and 0≤j≤n−z, putting r=y−z−x+2b:

    [n−z choose j]_q [z choose b]_q
      · q^((x−b)(z−b)+C(x,2)−C(b,2)) · [b choose r]_q · I_r,

where I_r counts nondegenerate alternating forms on r coordinates. It vanishes for odd or invalid r, and I_(2t)=q^(t(t−1))∏_(i=1..t)(q^(2i−1)−1), by GL/Sp. The final factors choose the radical and the form on its quotient. At x=n one necessarily has b=z and j=0, recovering Euler's principal-block law. At x+y=z the half-perimeter forces b=x and r=0, so the geodesic count is exactly [z choose x]_q. No alternating extension remains on that boundary.

## Independent replay

Enumerate all rank-three reduced-row-echelon bases in F_3^6 and retain the 80 isotropic subspaces for the form (v,w)↦Σ(v_i w_(i+3)+v_(i+3) w_i). For each z=0,…,3 use Q=<e_1,…,e_(3−z),f_(4−z),…,f_3> and count every (x,y) by the ranks of the stacked bases. All 64 counts match the formula. At z=x=y=2, there are 38 choices: 36 have (b,t)=(1,0), and 2 have (b,t)=(2,1). The full side-length triple, not just its parity bits, therefore forgets the extra register.

This is a finite comparison-space result. It makes no assumption that any given isotropic space in the comparison model comes from a completed degree-57 Moore graph.
