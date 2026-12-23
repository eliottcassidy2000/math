# All-order odd-prime precision gates for minimal equianharmonic banks

2026-12-23. Generalizes the rank-four p=3 mod9 and p=7 mod49 forks in the peer [odd-prime precision theorem](https://github.com/eliottcassidy2000/math/commit/f3f9551560a6da1fbed5681a4f06a9f1f497ea8f). Complements the dyadic two-shore order theorem and our [all-rank rational capacity](https://github.com/eliottcassidy2000/math/commit/dcecc2a361cb59f0858e13ddffa2d887393119bf).

Fix odd p, precision h≥1, k extra slopes beyond 0,I,infinity, and minimal central-simple degree n=2^floor(k/2) (not necessarily the minimum rational or local module rank). Work over R=Z/p^h. The uniform equations are exactly the Clifford equations v_i=2T_i−I with negative Gram −(2I+J), including ALL ordered quartet relations: the pairwise unit paravector inversion proof applies verbatim in any ring where 2 is a unit. We classify existence and exact numbers of last-operator lifts in a fixed preceding chart. Counts below are actual marked operators, not merely isomorphism classes.

## Odd k=2r+1: one scalar square controls the whole bank

Put D=2^r=n and δ=(-1)^(r+1)(k+2). If p∤k+2, a minimal-rank bank exists mod p iff δ is a square modulo p, and then at every precision (exactly two scalar last marks in the fixed chart). If p|k+2, put a=v_p(k+2). There is a bank through every h≤a. At higher precision there is a bank iff δ is a square in Q_p (a even and its unit part square). In the obstructed case the FIRST failure is p^(a+1). At fixed chart the number of last marks is

 h≤a: p^floor(h/2);
 h>a, δ square: 2 p^(a/2);
 otherwise: 0.

Proof: when p|k+2 the first k−1 generator Gram determinant 2^(k−2)(k+1) is a unit; if p∤k+2 but p|k+1, choose any nondegenerate even-rank complement to a unit-length line in the full unimodular form instead. Any unit symmetric form over Z_p with p odd orthogonalizes to unit diagonal entries. Its even Clifford algebra is Mat_D(Z_p): pairwise Clifford decomposition yields unit quaternion factors, each split integrally. For a quaternion (u,v) of unit parameters, if u is square use the split two-shore 2-square representation; otherwise use multiplication by sqrt(u) on the unramified quadratic ring and b·Frobenius with Norm(b)=v, solvable by surjectivity of the norm on residue units and successive lifts (trace surjective). The resulting 2-square matrices span the full matrix order (their reduction does, then Nakayama), and tensor factors give the assertion.

The orthogonal last generator z has square of valuation a (or unit in the unramified case). Multiply it by the previous even volume ω, which anticommutes with every preceding generator and commutes with z. Then B=ω z commutes with the full Mat_D chart, hence is scalar. Its square has squareclass δ; in the leading-principal chart it is (-1)^(r+1)2^(k−1)(k+2), differing from δ by an integral square unit at odd p. Thus the exact scalar equation is B²=c, with c of squareclass δ and valuation a. In the unramified alternative chart c is a unit in the same squareclass. The displayed counts follow by writing B=p^j b with b unit, or B=0; once h>a a root has j=a/2 and Hensel supplies two roots modulo p^(h-a), each with p^(a/2) free trailing digits.

## Even k=2r: two-shore product or unramified norm

At p∤k+2 the entire Gram is unimodular, so the finite matrix algebra argument supplies a minimal-rank bank at ALL precisions (n=2^r). No new precision obstruction. Now p|k+2, a=v_p(k+2)≥1. Pin the first k−2 slopes; their determinant 2^(k−3)k is a unit. Their Clifford order is Mat_D(Z_p), D=2^(r−1), and the residual multiplicity space has rank TWO because n=2D.

After orthogonalizing the final two generators against this prefix and to each other, multiply both by the prefix volume. This gives two commuting-with-prefix matrices X,Y in Mat_2(R), satisfying

 X²=u I, Y²=c I, XY+YX=0,

where u is a unit with squareclass (-1)^r(k+1) and v_p(c)=a. Explicitly the Schur complement of G_{k−2} has first pivot 2(k+1)/k and second 2(k+2)/(k+1); multiplication by the prefix volume changes both negative norms by the same unit (-1)^(r−1)2^(k−3)k. Thus u=(-1)^r 2^(k−2)(k+1), c=(-1)^r 2^(k−2)k(k+2)/(k+1). Mod p the squareclass of u is (-1)^(r+1), since k+1≡−1.

Pin X as well.

**Inert case:** u nonsquare mod p, precisely r even and p≡3 mod4. X is multiplication by sqrt(u) on the unramified quadratic rank-two R-algebra E (cyclic because residue polynomial irreducible). Every Y anticommutes with X iff Y=βσ, β∈E, where σ negates sqrt(u), by applying Y to the cyclic generator 1 and then to sqrt(u). Then Y²=Norm(β). Hence the exact number of last marks is

 h≤a: p^(2 floor(h/2));
 h>a, a even: (p+1)p^(h−1);
 h>a, a odd: 0.

Proof: unramified norm has valuation twice that of β, and norm on units is onto. For h≤a any β divisible by p^ceil(h/2) works. If h>a=2b write β=p^bγ; the norm condition on units modulo p^(h−2b) has kernel size (p+1)p^(h−2b−1), then the trailing b E-digits supply p^(2b) lifts. The first obstruction thus occurs at p^(a+1) iff a is odd.

**Split case:** u square mod p. The ±sqrt(u) eigenshores are direct summands (the eigenvalue difference is a unit). If both have rank1, then Y=[[0,β],[γ,0]], βγ=c. Exact count

 h≤a: p^h + h(p−1)p^(h−1);
 h>a: (a+1)(p−1)p^(h−1).

Indeed for β of valuation j<h there are (p−1)p^(h−j−1) choices and p^j possibilities for γ iff j≤a or c=0 mod p^h. The β=0 branch adds p^h when c=0; these give the formulas. All precisions have a balanced lift, e.g. β=1,γ=c. If one shore has rank2 and the other rank0, anticommutation forces Y=0; there is one last mark for h≤a, none beyond. Thus the all-precision lift is sensitive to the NAMED residue branch, not only its scalar capacity.

Because all changes used here are orthogonal and invertible at the selected odd prime, these are exact marked counts in the full uniform slope problem. In the inert case the absence at h>a, odd a excludes every preceding chart, since all preceding even-prefix modules of rank 2D are the same up to basis change and the irreducible X gives the sole unramified chart. In split case both rank distributions exist, so the global existence threshold is as stated despite the unstable one-shore branches.

## Examples and arithmetic interpretation

- k=4, n=4, p=3: r=2 even, a=1, inert; capacity of this seven-plane bank drops at mod9, exactly the peer's rank-four theorem.
- k=5, n=4, p=7: δ=−7, a=1, scalar; eight-plane uniform bank drops mod49.
- k=25, n=4096, p=3: δ=−27, a=3; the 28-plane bank survives mod3,9,27 and fails first at 81. No need to enumerate immense matrices.
- k=52, n=2^26, p=3: r=26 even, a=3; the norm version independently has the same delayed failure at 81.
- k=16, n=256, p=3: a=2, inert; every precision works even though residue norm is zero and the operator initially vanishes. The actual square-root/lift carries a factor p.

These are exact thresholds for minimal eigenspace dimension, not a classification of arbitrary multiplicity modules or dyadic precision. At larger multiplicity the final scalar/norm equations become matrix equations and require a new argument. All bad odd primes come from k+2 at the even-generator step; at odd steps unramified nonsquare center can already veto the first residue.

## Three archive links

- [Frobenius probe fibers and fractal tensor budgets](https://github.com/eliottcassidy2000/math/blob/main/research/frobenius-probe-fibers-gram-and-fractal-tensor-budgets.md): the Gram determinant alone misses base-prime Smith information. Here the actual split/inert rank-two multiplicity algebra recovers the difference; the factor p^(2 floor(h/2)) is a marked norm read.
- [THM-491 LRC ramification tower/Pisano signature](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-491-lrc-ramification-tower-pisano-signature.md): the corrected lifting statement retains the actual valuation delay. Here a=v_p(k+2) is exact rather than assumed one, so the p^4 examples are forced.
- [Binomial Frobenius first extension](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binomial-frobenius-shortest-cycle-and-mark-loss.md): the field extension choice determines which hidden orbit can return. The present split/inert choice changes the actual product equation into an unramified norm and changes the count precisely.
- The peers' dyadic conductor order is the 2-adic analog, where 2 is not invertible and no direct orthogonalization is available. None of these local orders proves absolute arithmetic gluing or unrestricted Erdős.

