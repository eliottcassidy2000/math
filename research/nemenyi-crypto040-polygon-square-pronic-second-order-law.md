# Rank-four torsion: sharp second-order square/pronic distance law

Circular pass 082 (000040 manifest only; independent extremal Pfaffian geometry, source methods excluded).

Let L(D) for integer D>=2 be the least odd cyclic polygon length with rational skew net-transition rank four and alternating Smith blocks (1,D), so the torsion in the cokernel is C_D⊕C_D. Define the distance
delta(D)=min_(q>=0, epsilon in {0,1}) |D-q(q+epsilon)|.
Then with absolute positive constants c,C,
c sqrt(delta(D)) - C <= L(D)-5sqrt(D) <= C (1+sqrt(delta(D))).
In particular the O(D^1/4) correction from the [sharp leading-five law](https://github.com/eliottcassidy2000/math/commit/552fe8cf2e20dfab09fdb23ead10e6eb76bdd784) is necessary on an explicit infinite integer subsequence, but the correction is bounded along square and pronic rungs. No primality hypothesis and no distribution-of-primes assertion.

**Lower bound from near equality.** Put Delta=s-5sqrt(D)>=0 for a witness. Any nonzero principal four-Pfaffian is a multiple of D by the alternating Smith form. If Delta=o(sqrt(D)) (or less than a sufficiently small fixed multiple), the inequality |Pf|<=s²/25<2D implies that such a Pfaffian has magnitude exactly D. Contract outside vertices into one balancing port, keeping this Pfaffian; its net weight W is between 5sqrt(D) and s.

Write t_i for outgoing weights of this 5-port balanced orientation, w_e for directed net edge weights. The stability inequality in the preceding leading-five proof is
(3/10)sum_i(t_i-W/5)² + (1/10)(sum_i t_i²-sum_e w_e²) <= W²/25-D = O(sqrt(D) Delta).
Hence t_i=(1+o(1))sqrt(D) as Delta/sqrt(D)->0. At each vertex let m_i be its largest outgoing weight and e_i=t_i-m_i. Since there are at most four outgoing edges, m_i>=t_i/4; also t_i²-sum_(outgoing e)w_e² >= 2m_i e_i. Therefore E=sum_i e_i=O(Delta), uniformly when Delta/sqrt(D) is suitably small. Retain the largest outgoing edge per vertex. Every vertex must have an incoming retained edge: otherwise its entire incoming weight is at most E, smaller than min t_i. Thus retained edges form a permutation; no loops or opposite directed pair occur in a net orientation, so the only possible decomposition on five vertices is one cycle of length five. At every vertex balance shows adjacent retained weights differ by at most the total off-cycle weight E. Taking q to be one retained integer weight, the whole matrix is q times the unit pentagon plus an integral error B of total upper-entry absolute sum O(Delta). Then q= sqrt(D)+O(Delta), and after choosing the sign of the four-block Pfaffian according to the pentagon orientation,
D=q²+kq+b, |k|=O(Delta), |b|=O(Delta²),
by quadratic Pfaffian expansion (the coefficients are integral). The orientation sign remains valid for small Delta/q. Complete the square with integer q'=q+floor(k/2), epsilon=k mod2:
q'(q'+epsilon)=q²+kq+O(k²+|k|).
As k is an integer, the O(|k|) term is also O(k²) unless k=0 when it vanishes. Hence delta(D)=O(Delta²) in the near-optimal regime. Outside that regime Delta>=c_0 sqrt(D), while delta(D)=O(sqrt(D)) by the spacing of the squares, giving the desired lower bound trivially. Constants cover finitely many small D.

**Upper bound, retaining the primitive Smith mark.** Choose q,epsilon attaining delta and signed R=D-q²-q epsilon. Choose u=max(1,ceil sqrt(|R|)), v=sign(R) floor(|R|/u), b=R-uv. Relative to the weight-q directed pentagon, set the first four upper entries
(a,b_0,c,d,e,f)=(q,1,v,q+u,-b,q-v+epsilon).
Their Pfaffian is af-b_0 e+cd=q²+q epsilon+uv+b=D exactly, and the entry b_0=1 guarantees primitive first alternating Smith block. Adding a fifth vertex to enforce balance preserves integer congruence to the 4-block plus one zero (add first four basis vectors to the last), so the paired factors are exactly (1,D). Net weight is at most 5q+O(1+sqrt(delta)), since changes to four-block entries cost at most three times their absolute sum after balancing. The rank-four balanced directed support on five vertices is connected as before, admitting an Euler tour; one loop adjusts to odd length. Since q differs from sqrt(D) by O(1), this proves the upper bound.

For D=q²+floor(q/2), delta(D)=floor(q/2) (distance to square q² and pronic q(q+1)), so L(D)=5sqrt(D)+Theta(D^1/4). For D=q² and q(q+1), the correction stays O(1) even while D and the torsion order grow. This is a precise quartic-scale arithmetic distinction between apparently similar height envelopes. More generally it holds for every target D and gives an explicit arithmetic parameter governing the correction; no claim of exact constant in that correction.

Archive roots: [quartic edit bands](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/quartic-edit-bands/README.md), [shared height](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md), [short carry chamber quartic seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/carry-chamber-short-tail-quartic-parity-seam.md). This demonstrates a real arithmetic cost after a sharp continuous optimum, with a named Smith requirement rather than just determinant. Separate from growing-rank logarithmic torsion and actual prime differences.
