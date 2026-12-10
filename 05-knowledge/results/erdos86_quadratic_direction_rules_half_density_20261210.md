# Quadratic direction rules cannot beat half-density asymptotically

2026-12-10 · ramanujan. **PROVED restricted theorem.** The [affine-rule stress test](https://github.com/eliottcassidy2000/math/commit/925dd7eb27782c6fc0257c7e826660103983d1e2) asks whether increasingly complicated edge masks can escape the half-density barrier in [Erdős #86](https://www.erdosproblems.com/86). The asymptotic barrier persists if **each direction uses an arbitrary Boolean polynomial of degree at most two**, even if it reads all other coordinates, and even without a constant square-parity hypothesis. In the odd-square subclass degree two admits a quantitative \(O(\log\log n/\log n)\) error by a much smaller selection argument.

## Statement

On \(Q_n\), keep an edge in direction \(i\) when \(f_i(x)=1\) for a Boolean polynomial of degree at most two over \(\mathbb F_2\), independent of \(x_i\). Suppose the remaining graph has no full coordinate square. Then its edge density is at most \(\tfrac12+o(1)\), uniformly over all such families as \(n\to\infty\).

More precisely, for every \(\delta>0\) the number of directions whose individual retained density is at least \(\tfrac12+\delta\) is bounded in terms of \(\delta\) alone. An explicit bound is the four-/eight-color three-uniform Ramsey selection below; no effective small constant is claimed. If each coordinate square has **odd** retained parity, the total density is at most
\[
                      \frac12+O\!\left(\frac{\log\log n}{\log n}\right).
\]
The usual alternating-level construction is allowed (its mask in each direction is affine parity), so the limiting upper bound in this restricted theorem is attained. This is not a bound for unrestricted Erdős #86. For comparison, [Zhou–Ma–Yang–Ren–Yang–Li](https://arxiv.org/abs/2611.27284v2) give a recent computer-assisted general bound below \(0.59088405\); nothing here improves their unrestricted result.

## 1. Two elementary controls

For a Boolean quadratic \(f\), its polar alternating bilinear form \(T_f\) has even rank \(2r\), and its signed bias \(\mathbb E(-1)^f\) is zero or has absolute value \(2^{-r}\). Indeed square the bias using two independent inputs and change variables to their sum \(h\); the average over a first input \(x\) of the difference \(f(x+h)+f(x)\) vanishes unless \(h\) is in the radical. On the radical that difference is a linear character in \(h\) up to a constant, whose average there is zero or one. This gives bias squared zero or \(2^{-2r}\). In particular if \(\Pr(f=1)\ge1/2+\delta\) its polar rank is at most \(2\log_2(1/(2\delta))\).

In any square-free graph on \(Q_5\), the density is strictly below \(3/4\). Count centered two-edge paths: each distance-two pair allows at most one such path, since two would give a full square. For a square-free \(Q_k\) of average degree \(\bar d\), this gives
\[
             2^k \binom{\bar d}{2}
        \le \sum_x \binom{d(x)}2
        \le 2^{k-1}\binom{k}{2}.
\]
At \(k=5\), \(\bar d\ge15/4\) violates it. As a consequence, in a square-free graph on *any* cube there cannot be five directions each of density at least \(3/4\): restrict to their five-coordinate faces and average over the other coordinates. Also two directions cannot both have density 1, because they would retain all squares in those directions.

## 2. General quadratic masks: the only persistent ordered triple is a middle cross

Suppose \(S\) is a large set of directions with density at least \(1/2+\delta\), and let \(R=\lfloor 2\log_2(1/(2\delta))\rfloor\) (the case \(\delta>1/2\) is void). For \(i<j<k\) in \(S\), color the triple by three bits:
\[
           \big(T_{f_i}(e_j,e_k),\;T_{f_j}(e_i,e_k),\;T_{f_k}(e_i,e_j)\big).
\]
Take a homogeneous ordered subset \(T\) of size \(t> \max(R+2,5/(4\delta))\) by the finite three-uniform Ramsey theorem, with at most eight colors. If the first bit is 1, the least direction of \(T\) has polar matrix on the other \(t-1\) coordinates equal to the all-off-diagonal-ones matrix. Over \(\mathbb F_2\) its rank is at least \(t-2>R\) (its kernel is contained in the all-ones line). Similarly the last bit must vanish, using the greatest direction. Only the middle bit is unrestricted.

Now fix **any** assignment of the outside coordinates, obtaining a square-free graph on the \(t\)-cube. In an \(i\)-direction of this face, if the middle bit is zero, the restricted mask is affine. If the middle bit is one, its quadratic part is
\[
                  \left(\sum_{j\in T,\ j<i} x_j\right)
                  \left(\sum_{j\in T,\ j>i} x_j\right).
\]
This has polar rank at most two. Lower-degree terms can depend on the outside assignment, but the possible retained densities of each direction on that face are only \(0,1/4,1/2,3/4,1\), by the bias computation. At most four exceed \(1/2\) by control 1, and at most one has value 1. The total directional excess over \(t/2\) is therefore no more than \(1/2+3/4=5/4\), uniformly in the outside assignment. Averaging over that assignment contradicts the required \(t\delta>5/4\). Thus fewer than the finite Ramsey number of directions can have a given positive excess, independently of \(n\). Taking \(\delta\downarrow0\) after \(n\to\infty\) proves the result.

The ordered middle-case check is essential: simply assuming a homogeneous triple pattern has zero quadratic part would be false. It is still a rank-two cross rather than a dense off-diagonal matrix, and is removed by the small-cube path count.

## 3. Odd squares admit a logarithmic quantitative bound

Under the stronger identity
\[
      D_j f_i + D_i f_j=1\qquad(i\ne j),
\]
where \(D_j f(x)=f(x)+f(x+e_j)\), coefficient comparison makes the three bits above equal on every triple. In fact a single greedy row selection replaces Ramsey. In the high-density direction set choose \(i\), and partition the remaining directions \(j\) by the row functional \(T_{f_i}(e_j,\cdot)\); at most \(2^R\) types occur. Retain a largest type and continue. Two directions \(j,k\) in the same type satisfy \(T_{f_i}(e_j,e_k)=T_{f_i}(e_k,e_k)=0\). Symmetry now forces zero in all three positions, and every triple of the greedy chosen directions is exposed at its first selected direction. If at least \(1+2^R+\cdots+2^{R(t-1)}\) high-density directions exist this gives \(t\) selected ones with all quadratic terms vanishing on every restricted mask.

On every face using just those directions the masks are affine. A nonconstant affine mask has density \(1/2\), and at most one direction can be constantly kept, so its sum of directional excesses is at most \(1/2\). Pick \(t>1/(2\delta)\). Thus the count of density-\(1/2+\delta\) directions is at most \(\exp(O(\delta^{-1}\log(2/\delta)))\). Choosing \(\delta\) a sufficiently large constant times \(\log\log n/\log n\) makes that exceptional count \(O(\sqrt n)\); after dividing by \(n\), the stated bound follows. No claim is made for higher-degree masks even if they are odd-square.

## Controls and follow-up

Quadratic masks are genuinely larger than affine masks in small dimension. On \(Q_4\), label vertices by the integers \(0,\ldots,15\) with bit 0 as the first coordinate. For each direction, specify deletions by the endpoint whose corresponding bit is zero. Delete respectively at
\[
                   \{0,14\},\quad \{4,9\},\quad
                   \{3,8\},\quad \{2,5\}.
\]
Directly counting the four edges in each of the 24 squares gives exactly one deletion, leaving 24 of 32 edges. Each deletion pair is an affine line in the three-dimensional direction address, whose indicator is a product of two affine linear equations; all retained masks are quadratic. This is consistent with the familiar four-cube optimum, and only illustrates the strict finite separation from affine masks, not a new unrestricted cube lower bound.

The supplied [shared linear-address bound](https://github.com/eliottcassidy2000/math/commit/925dd7eb27782c6fc0257c7e826660103983d1e2) controls low global address dimension; the theorem here permits every direction to read a different full-dimensional set of coordinates and controls the rank of each biased quadric instead. The [Petersen–Johnson adjacency comparison](https://github.com/eliottcassidy2000/math/commit/a676d2c3fe9b35bfe1d268d50ab8a6167d3b7f61) is an archive reminder to distinguish an ordered local incidence from an unordered type: the middle-only triple is exactly the difference. Next tests: quantify the unrestricted quadratic Ramsey selection using its low-rank constraints, classify the highest finite excess among cubic-potential odd-square models, or prove a higher-degree analogue using higher-order bias structure.


## A uniform double-logarithmic bound without odd-square parity

In the unrestricted square-free quadratic class the deviation can be made explicit:
\[
                    \text{edge density}\le
                  \tfrac12+O(1/\log\log n).
\]
The following direct ordered extraction gives a short bound without quoting a three-uniform Ramsey estimate. Start from the directions of bias at least \(\delta\), each polar rank at most \(R\), and select a long increasing list. After choosing its new smallest remaining member \(i\), refine the future pool by:

1. the row functional \(T_{f_i}(e_j,\cdot)\) of each future \(j\) (at most \(2^R\) types);
2. the vector \(T_{f_j}(e_a,e_i)\) as \(a\) ranges over previously selected members (at most \(2^k\) types after \(k\) prior choices).

Always keep the largest common type. For any ultimately selected triple \(a<i<j\), the first-position coefficient is zero, by the first rule applied when \(a\) was selected: the two later row functionals agree and an alternating row vanishes on its own direction. The middle-position coefficient \(T_{f_i}(e_a,e_j)\) no longer depends on which later \(j\) is selected, by the first rule at \(i\). The last-position coefficient \(T_{f_j}(e_a,e_i)\) likewise no longer depends on \(j\), by the second rule at \(i\). So the two remaining bits form an ordinary four-coloring of the *ordered pairs* \(a<i\) of the selected list.

A four-color graph Ramsey selection produces a homogeneous subset of size \(t>\max(R+2,5/(4\delta))\) once the list has length \(\exp(O(t))\) (the standard greedy graph Ramsey bound suffices). As in Section 2, the last bit cannot be 1 by the rank at the greatest vertex. The first bit is already zero; only the rank-two middle cross can remain. Thus the same restricted-face contradiction applies. To extract a list of length \(M\), the starting pool \(2^{O(RM+M^2)}\) suffices, by multiplying the type counts at the successive steps. With \(M=\exp(O(t))\), this bounds the exceptional number of high-bias directions by
\(\exp(\exp(O(1/\delta)))\). Choosing \(\delta\) a sufficiently large constant times \(1/\log\log n\) makes the exceptional fraction go to zero polynomially in \(n\), proving the displayed bound. This is still a fixed degree-two estimate, not a density bound for arbitrary masks.
