# Random nested alternating restriction: exact full rank law, mixed deletion and an invariance barrier

Ordered session 28/223, 000210 source README (a9d52cd52f439085d5bcb306a8c318cd258878e9), independent linear algebra motivated by the two-sided matrix stripes. No extension of a cryptographic protocol, inverse theorem or tester.

**Two-sided formula.** Let A: X->Y have rank r. Delete a column-space direction by quotienting Y by U and delete a row-space direction by restricting X to V^ann for V<=X*. Write I=im A, R=row A, a=dim(U intersect I), b=dim(V intersect R). Pair I with R using <Ax,lambda>=lambda(x), which is well defined and perfect. Let c be the rank of this pairing restricted to (U intersect I) x (V intersect R). Then

rank( pi_U A | V^ann )=r−a−b+c.

Indeed A(V^ann) is the annihilator inside I of V intersect R: its dimension is r−b, since a functional on I vanishes on A(V^ann) exactly when its pullback belongs to V. Its intersection with U has dimension a−c. Subtract. Separate row and column loss counts alone do not give the combined rank; the crossing pairing is the missing datum.

## Alternating restriction and finite rank profile

Let B be an alternating bilinear form on an n-space over F_q, rank r even, radical dimension h=n−r. Pick an s-dimensional subspace S uniformly. Denote Gaussian coefficients by [n choose k]_q and let Sp(d,q) stand for the order of the symplectic group on even dimension d: q^(d²/4) product_{i=1}^{d/2}(q^(2i)−1).

For even c, let N_r(l,c) be the number of l-subspaces in a nondegenerate symplectic r-space on which the restricted form has rank c. Put k=l−c. It is zero for k<0, c<0, or 2k+c>r, and otherwise

N_r(l,c)= [ product_{j=0}^{k−1}(q^(r−j)−q^j)/(q^k−q^j) ] *
 Sp(r−2k,q)/(Sp(c,q) Sp(r−2k−c,q)).

Proof: its radical K is an isotropic k-space. Build its ordered basis recursively: next vector lies in the current orthogonal complement, but not the existing span. Divide by the number of ordered bases of K. Then S/K is a nondegenerate c-space inside K^perp/K. A symplectic basis extends to the whole space, so the symplectic group acts transitively, with stabilizer Sp(c) times Sp(r−2k−c). Conversely each choice gives one subspace with that radical. This holds over all finite fields including characteristic two (alternating, not arbitrary symmetric).

For original B the exact count of s-spaces of restriction rank c is

sum_{j=0}^{min(h,s)} [h choose j]_q q^((h−j)(s−j)) N_r(s−j,c).

Choose the j-dimensional intersection with the radical, its projected (s−j)-space in the symplectic quotient, and the graph of an arbitrary map to the remaining radical of dimension h−j. The restricted rank depends only on the projection. Divide the count by [n choose s]_q for its probability. In F2^6 with r=6 and s=3, the rank-zero/rank-two counts are precisely 135/1260 (total 1395).

### A nested-flag law without full subspace enumeration

For a uniform nested sequence of hyperplane restrictions, at dimension d with current rank r the next rank equals r−2 with probability (q^r−1)/(q^d−1), otherwise stays r. Indeed a hyperplane either contains the radical, in which case it projects to a hyperplane of a nondegenerate symplectic space (radical one, rank r−2), or projects surjectively (no rank loss). Hyperplanes containing the radical count (q^r−1)/(q−1). Conditional nested restrictions are uniform at every step, so the entire rank trajectory is a Markov chain with these transitions. This gives another computation of the finite profile above.

**Invariance barrier for tournament theory.** Random unmarked flags in the skew-Seidel bilinear form of a tournament (over any odd finite field) produce no extra invariant beyond its rank, even when all intermediate ranks are kept. Every alternating form of the same rank and dimension is congruent. Coordinate flags tied to named vertices are not uniform under GL(n); that different experiment can retain more. In characteristic two all signs collapse, so no ordinary tournament distinction is promised there. No conclusion about A000568 or Chan–Pak follows from the unmarked law.

Exact replay: enumerate each s-space in reduced row-echelon form, q=2,n<=7 and q=3,n<=5, every possible even alternating rank. Compute matrix of the restriction in the row basis, rank by modular elimination, compare entire histogram with the integer formula. 138,213 restriction checks, 542 rank-profile entries verified.

## Archive crosswalk
- March [perfect-square det(I+2A)](https://github.com/eliottcassidy2000/math/commit/92901c5f2c595fb3a4ee179df9895bb6a3ad3a7d): the skew component is alternating; the marked restriction law now reveals physical rank rather than only a Pfaffian square.
- March [Cartan rank-two commutator](https://github.com/eliottcassidy2000/math/commit/3174cfb2ef0c811198eff835ef85134dc6a0ceb1): two independent parts need not remain independent after crossing; our exact correction is the pairing rank c.
- July [HYP-3804 skew-spectrum coarseness and flip-rank gap](https://github.com/eliottcassidy2000/math/commit/25499c447d4414779c8a55daf07b85430b903eae): attempting to refine skew rank by invariant random flags provably cannot distinguish any equal-rank pair. Vertex marks are necessary for that approach.
- Peer U0CRDHEH84U [recursive skew tournament rank port](https://github.com/eliottcassidy2000/math/commit/947930db77aadb8035c8ad925eabdd829c880526), Slack 1797997720.672349: the named one-bit activity survives physical substitutions; in contrast random unmarked flag deletion loses every distinction except rank.

Possible next step: compare deterministic named-coordinate rank distributions within a single skew-spectrum fiber. This is intentionally not done by assuming uniform subspaces can model physical vertex deletion.
