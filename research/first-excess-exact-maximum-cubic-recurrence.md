# Exact maximum value of the first-excess fiber by one cubic recurrence

The [all-radix location theorem](https://github.com/eliottcassidy2000/math/commit/39c96e14f5d71d0d2ea0fc9cbd03ac99f3faa9ee) identifies the maximizing words. It also lets us evaluate the maximum without searching any residue classes, in O(log r) matrix multiplications for length r.

For b>=3 use m=2b−1, C=binom(m,b), L=m, K=binom(m,b−2). Order relative carries −1,0,1. With target digit b−1, the possible k are b−1+b c'−c. Direct evaluation of their binomial weights gives

    D = [[1,C,0],[0,C,1],[0,K,L]].
    A = [[0,C,1],[1,C,0],[L,K,0]] = D R,

where R exchanges ±1. The other central digit gives RDR. For a prescribed reference central word, the total offset difference of any fiber word is at most b(b^r−1)/(b−1), which is strictly below 2(b^r+1); hence its initial relative carry is in [-1,1]. This interval is invariant: |k−k_ref+c|<=b+1<2b. Thus the three-state relative table counts the full fiber exactly.

Moving every reflection to an adjacency as in the ternary proof replaces the reflected product trace by an ordinary trace with A at alternating adjacencies, D at defects. Therefore for odd r the maximum is tr(A^r); for even r it is tr(D A^(r−1)). Define u_n=tr(A^n), v_n=tr(D A^n) for n>=0. Both obey the same exact order-three recurrence by Cayley–Hamilton:

    s_(n+3)= C s_(n+2) + (C+L) s_(n+1) − (CL−K) s_n.

The optimal values are u_r and v_(r−1), respectively. Either initial triple is obtained by multiplying just the displayed matrices. At b=3 the maxima for r=2,3,4,5 are 115,1315,14455,160375. Independently replayed both parities by exact direct residue convolution for all radices 3 through 8 and r=2 through 5.

The matrix A is primitive (strongly connected digraph and a loop), so the per-lane growth limit of either parity is its Perron root, the largest real zero of λ³−Cλ²−(C+L)λ+CL−K. Indeed tr(A^r)/ρ^r tends to one, while tr(D A^(r−1))/ρ^(r−1) tends to a positive left-right matrix coefficient. Separately the binary value is [4^r−2^r+1](https://github.com/eliottcassidy2000/math/commit/3b9f1d558ade85dec5e18fdc13547d74503de0fe).

Archive connections: [one named overlap versus symmetry quotient](https://github.com/eliottcassidy2000/math/commit/47d5a08f82cc8895004712dea84c3dd0917ca671) distinguishes the retained defect from its translated copies; [ternary three-state cone](https://github.com/eliottcassidy2000/math/commit/72c7e53e4353ebb9cda86997026f1672f127a101) supplies the reflected adjacency conversion; [Golay carry depth](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euler_golay_excursion_depth_vs_carry_exact_eleven_identity_20261212.md) is another instance of collapsing interior excursions while retaining a marked transfer. This computes the carry maxima, not digit frequencies of any particular real number.
