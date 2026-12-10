# Higher cup moments come from extremely rare exact kernels

This connects [the critical-window pair calculation](https://github.com/eliottcassidy2000/math/commit/e8af90810589f95fee4bc27e7e5616113b30d56e) with [Fermat's Gaussian support law](https://github.com/eliottcassidy2000/math/commit/62799cabcf4086bdccc82f785532f78864764b78). We distinguish sampling a typical board from sampling a board with weight equal to its number of ordered witness tuples. They are very different near the threshold.

Use the independent uniform F_q board, fixed q, with d²=n log_q(q+1)+O(1), and let C_q=prod_(h≥1)(1-q^(-h))^(-1), lambda=C_q(q+1)^n q^(-d²). A carrier is a full-support exact kernel K=ker(A_SS-D) on a support S, for some diagonal D. A witness W is a mutually cup-zero d-space, and its support uniquely determines the diagonal equation satisfied by W. In particular its unique carrier is an exact kernel on that support. Count ordered distinct d-witnesses in the same carrier by H_m (m fixed). Put a=(m-2)d/2 and theta_q(a)=sum_(z∈Z) q^(-(z-a)^2).

**Theorem.** For fixed m≥3,

    E H_m = (1+o(1)) lambda C_q^m q^(a²) theta_q(a).

Thus the *raw* mth factorial moment of the total witness count is at least exponentially large in d², even though its first and second moments stay bounded. Under the weighted law that chooses a board and one of its same-carrier ordered m-tuples with weight proportional to their count, the carrier dimension is md/2+O_P(1). Its centered dimension offset j-a (j=dim K-d) has the discrete Gaussian law with weights q^(-(j-a)²), with the integer or half-integer lattice given by parity. Independently in the limit, its support size has mean center nq/(q+1) and the binomial Gaussian fluctuation of width sqrt(nq)/(q+1). In particular all witnesses in these tuples have the same conductor set. This is the iterated conductor model at q=3, not a claim about an analytic Habiro carrier.

## One kernel, exact extension, and the saddle

For r linear in d and a specified support of size s linear in n near nq/(q+1), the number of full-support r-spaces is (C_q+o(1))q^(r(s-r)), uniformly. Given such a space K, its marginal witness cost is q^(-s(r-1)), since the unique diagonal value in each used row leaves r-1 independent linear conditions. Conditional on this event and its diagonal, the residual map from F_q^S/K into F_q^S is uniform; its chance of noninjectivity is O_q(q^(-r)). So the exact-carrier expected count of dimension r, marked by S, is

    (C_q+o(1)) q^(s-r²),

and bounded by C_q q^(s-r²) for all s,r. This calculation counts exact kernels rather than naming independent diagonals that might realize the same subspace.

If the full-support carrier has dimension r=d+j, its number L_d(K) of d-subspaces with full support differs from [r choose d]_q by at most s [r-1 choose d]_q: each coordinate hyperplane restricts K by one. The relative bound is O_q(n q^(-d)), uniform in K. For j=a+O(1), Gaussian coefficients give

    (L_d(K))_m = (1+o(1)) C_q^m q^(mdj).

For any j≥0 it is bounded by C_q^m q^(mdj). Sum expected carriers over S: the factor q^s yields (q+1)^n, with exponentially small relative error outside the linear band. Now mdj-(d+j)^2+d² = a²-(j-a)^2. The Gaussian summable tail proves the formula and dimension law, with no unseen larger-j contribution. The support weight is asymptotically the same Bernoulli mask for every j within bounded distance of a, which proves the marked Gaussian and its independence from the offset.

## How rare are the comparable boards?

For fixed j≥1, let r=d+j and let Z_r count exact carriers of dimension r. Then

    P(Z_r>0) ~ E Z_r ~ lambda q^(-2dj-j²).

For the second equivalence, use the exact-carrier expectation above. For the first, the previous pair proof works uniformly with r replacing d. Disjoint space pairs contribute at most (E Z_r+o(E Z_r))². For intersecting space pairs write t for intersection dimension. If t<3 log_q n, the global bound on their expectation is O((E Z_r)^2 exp(-c_q n)). If t is larger, same-mask/full-overlap pairs cannot both be exact kernels for the same diagonal; the coordinate-cost bound for all remaining pairs introduces O_q(n q^(-t))≤O_q(n^(-2)). Summing the Gaussian bound in r-t gives O_q(n^(-2) E Z_r). Therefore E[(Z_r)_2]=o(E Z_r), and the first two Bonferroni terms suffice. Also P(any witness of dimension at least r+1)≤O_q((q+1)^n q^(-(r+1)^2))=o(E Z_r), by counting (r+1)-spaces. Thus this probability also describes the event that the largest witness dimension is exactly d+j.

For j=1 the typical cluster on such a rare board has about q^(d+1)/(q-1) d-witnesses on one support. These carriers alone contribute asymptotically lambda q/(q-1)^2 to the pair moment: 0.75 lambda at q=3, out of the full 0.785312... lambda excess. They already force an exponentially growing third moment. The theta saddle shows that still larger carriers, near dimension 3d/2, dominate the third same-carrier moment.

## An exact finite cross-check

The n=3, d=2, q=3 enumeration in the previous note has one board with X=13: its three 2-coordinate witnesses have their own carriers, and the ten full-support planes lie in one 3-dimensional carrier. The other 728 off-diagonal boards have no carrier containing two distinct full-support 2-witnesses. Indeed a carrier larger than dimension 2 needs size 3 and dimension 3, forcing the whole off-diagonal board to vanish. Among the thirteen planes in F_3^3, exactly the three coordinate planes have smaller support. Thus sum H_2=10·9 and sum H_3=10·9·8; divides by 729 to give the two expectations in this finite check. This is distinct from the sum of all X(X-1)=324.
